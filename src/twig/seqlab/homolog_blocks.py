"""Experimental fragment trimming from local protein alignment tracebacks."""

import csv
import fcntl
import hashlib
import json
import re
import sqlite3
import sys
from collections import defaultdict
from contextlib import ExitStack, closing
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from loguru import logger

from twig.locus.annotation import _translate, _unique_fasta
from twig.seqlab.fragment_coordinates import _open_index, _project_fragments
from twig.seqlab.fragment_review import _review_fragments, _trace
from twig.seqlab.interval_alignment import _reviewed_mask, _short_masks
from twig.seqlab.isoform_naming import _read_parent_map
from twig.seqlab.protein_identity import _sample_rows
from twig.seqlab.trace_cache import _cached_search
from twig.utils import TwigError
from twig.utils.provenance import capture_artifact, record_event, run_command
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.scratch import diamond_tmpdir
from twig.utils.legacy import upgrade_receipt

_VERSION = 3
_DIAMOND = Path(sys.prefix) / "bin" / "diamond"
_CIGAR = re.compile(r"([1-9][0-9]*)([MID=X])")
_INFO = (
    "seqName",
    "initialSeqLength",
    "nbKeep",
    "nbTrim",
    "nbInformativeTrim",
    "percentHomologExcludingExtremities",
    "percentHomologIncludingExtremities",
    "keptSequences",
    "trimMethod",
)


def _command(*args):
    cmd = [str(x) for x in (_DIAMOND, *args)]
    result = run_command(cmd, capture_output=True, text=True)
    if result.returncode:
        raise TwigError(f"DIAMOND {args[0]} failed: {result.stderr.strip()}")
    return result.stdout.strip()


def _external_db(pep, expected, cache):
    """Build a content-addressed database once for concurrent family jobs."""
    if digest_file(pep) != expected:
        raise TwigError(f"Prepared external protein checksum changed: {pep}")
    version = _command("version").split()[-1]
    cache.mkdir(exist_ok=True, parents=True)
    stem = cache / f"{expected}-diamond-{version}"
    db = Path(f"{stem}.dmnd")
    receipt = Path(f"{stem}.sha256")
    with Path(f"{stem}.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if (
            db.is_file()
            and receipt.is_file()
            and digest_file(db) == receipt.read_text().strip()
        ):
            return db
        with TemporaryDirectory(dir=cache) as tmp:
            built = Path(tmp) / "proteins.dmnd"
            _command(
                "makedb",
                "--ignore-warnings",
                "--quiet",
                "--threads",
                "1",
                "--in",
                pep,
                "--db",
                built,
            )
            if digest_file(pep) != expected:
                raise TwigError(f"External PEP changed while indexing: {pep}")
            tag = Path(tmp) / "sha256"
            tag.write_text(digest_file(built) + "\n")
            built.replace(db)
            tag.replace(receipt)
    return db


def _blocks(qstart, sstart, cigar, minimum):
    """Return anchored (query AA, subject AA) intervals in one ordered HSP."""
    q, s = qstart - 1, sstart - 1
    if not cigar or "".join(m[0] for m in _CIGAR.finditer(cigar)) != cigar:
        raise TwigError(f"Invalid DIAMOND CIGAR: {cigar}")
    spans = []
    for size, operation in _CIGAR.findall(cigar):
        length = int(size)
        qnext = q + (length if operation != "D" else 0)
        snext = s + (length if operation != "I" else 0)
        if operation in "M=X" and length >= minimum:
            spans.append((q, qnext, s, snext))
        q, s = qnext, snext
    return spans


def _search(query, db, output, external, cache=None, db_pin=None, *, fixed_seeds=False):
    options = [
        "--ignore-warnings",
        "--threads",
        "1",
        "--sensitive",
        "--quiet",
        "--evalue",
        "1e-5",
        "--max-target-seqs",
        "8" if external else "0",
        "--max-hsps",
        "4",
        "--outfmt",
        "6",
        "qseqid",
        "sseqid",
        "bitscore",
        "qstart",
        "sstart",
        "cigar",
        "qend",
        "send",
        "slen",
        "btop",
    ]
    if fixed_seeds or cache:
        # Fix the seeding algorithm so searching a small batch of misses does not
        # implicitly switch DIAMOND algorithms relative to a cold cache.
        # A small batch against an entire reference proteome benefits from
        # indexing the queries. Keep the all-family search double-indexed.
        options.extend(["--algo", "1" if external and fixed_seeds else "0"])

    def search(src, dest):
        # Scratch location is not part of the cache key (options).
        _command(
            "blastp",
            "--db",
            db,
            "--query",
            src,
            "--out",
            dest,
            *options,
            *diamond_tmpdir(),
        )

    if cache:
        try:
            status = _cached_search(
                query,
                output,
                cache,
                [db_pin, _command("version"), digest_file(_DIAMOND), options],
                search,
            )
        except sqlite3.Error as exc:
            logger.warning(
                "DIAMOND hit cache {} unavailable ({}). Searching without it.",
                cache,
                exc,
            )
            search(query, output)
        else:
            record_event("homolog_blocks", "cache", external=external, **status)
    else:
        search(query, output)
    capture_artifact(output, "external_hsps" if external else "family_hsps")


def _hit_reader(stream, targets, ref_assembly, minimum, ends, size):
    """Index contiguous query runs, expanding only the current query's HSPs."""
    # A large family can emit millions of HSPs. Keep offsets into the
    # original file so even non-contiguous hits and repeated CDS queries
    # preserve their full support, frame alternatives and minority vetoes.
    offsets = defaultdict(list)
    start = position = 0
    previous = None
    for line in stream:
        try:
            query = int(line[: line.index(b"_")])
        except ValueError as exc:
            raise TwigError("Invalid DIAMOND query identifier") from exc
        if not 0 <= query < size:
            raise TwigError(f"Unknown DIAMOND query index {query}")
        if query != previous:
            if previous is not None:
                offsets[previous].append((start, position))
            start = position
            previous = query
        position += len(line)
    if previous is not None:
        offsets[previous].append((start, position))

    def lookup(i):
        hits = defaultdict(dict)
        traces = []
        for start, end in offsets.get(i, ()):
            stream.seek(start)
            for line in stream.read(end - start).decode().splitlines():
                qid, sid, score, qstart, sstart, cigar, qend, send, slen, btop = (
                    line.split("\t")
                )
                frame = int(qid.split("_")[1])
                qstart, sstart = int(qstart), int(sstart)
                blocks = _blocks(qstart, sstart, cigar, minimum)
                if not blocks:
                    continue
                subjects = [(ref_assembly, sid)] if ref_assembly else targets[int(sid)]
                trace = _trace(
                    frame, qstart, int(qend), sstart, int(send), int(slen), btop, blocks
                )
                for assembly, name in subjects:
                    hits[assembly].setdefault((frame, name), []).append(
                        (float(score), blocks)
                    )
                    traces.append(
                        (
                            assembly,
                            name,
                            bool(ref_assembly),
                            ends.get((assembly, name), (False, False)),
                            trace,
                        )
                    )
        return hits, traces

    return lookup


def _ranges(mask):
    indices = np.flatnonzero(np.diff(mask, prepend=False, append=False))
    return list(zip(indices[::2].tolist(), indices[1::2].tolist(), strict=True))


def _evidence(length, by_assembly, own, panel_limit):
    """Accumulate one vote per independent assembly, including competing frame evidence."""
    coverage = np.zeros(length, dtype=np.int32)
    bridges = np.zeros_like(coverage)
    other_frame = np.zeros(length, dtype=bool)
    sources = []
    # Self hits and alternative isoforms of the query cannot corroborate the locus.
    candidates = [
        (assembly, subjects)
        for assembly, subjects in by_assembly.items()
        if assembly != own
    ]

    def strength(subjects):
        return max(score for hsps in subjects.values() for score, _ in hsps)

    candidates.sort(key=lambda item: (-strength(item[1]), item[0]))
    for assembly, subjects in candidates[:panel_limit]:
        supported = np.zeros(length, dtype=bool)
        bridged = np.zeros(length, dtype=bool)
        ranked = sorted(subjects, key=lambda k: (-max(s for s, _ in subjects[k]), k))
        # Retain two competing loci per frame. A second frame can rescue a disrupted CDS.
        choices = [
            key
            for frame in range(3)
            for key in [k for k in ranked if k[0] == frame][:2]
        ]
        for frame, name in choices:
            spans = set()
            for _, blocks in subjects[(frame, name)]:
                spans.update(blocks)
            chain = sorted(spans)
            for q0, q1, _, _ in chain:
                start, end = frame + 3 * q0, frame + 3 * q1
                if not 0 <= start < end <= length:
                    raise TwigError("Protein hit exceeds its source CDS")
                supported[start:end] = True
                if frame:
                    other_frame[start:end] = True
            # The empty query interval requires adjacent, ordered flanks on the
            # same subject. Different paralogs or reversed HSPs cannot bridge it.
            if frame == 0:
                for a, b in zip(chain, chain[1:]):
                    if b[0] > a[1] and 0 <= b[2] - a[3] <= 2:
                        bridged[3 * a[1] : 3 * b[0]] = True
            sources.append(
                [assembly, name, frame, max(s for s, _ in subjects[(frame, name)])]
            )
        coverage += supported
        bridges += bridged
    return coverage, bridges, other_frame, sources


def _classify(seq, peers, reference, assembly, args, available):
    length = len(seq)
    quorum = args.min_homology_coverage
    counts, bridges, shifted, hits = _evidence(length, peers, assembly, max(8, quorum))
    ref, _, ref_shift, ref_hits = _evidence(length, reference, assembly, 1)
    supported = counts >= quorum
    protected = (counts > 0) | (ref > 0)
    possible = (bridges >= quorum) & ~protected
    vetoes = set()
    if possible.any():
        # A minority exon in a distant assembly or third paralog may lie outside
        # the scoring panel. Give every significant hit a veto over trimming.
        for collection in (peers, reference):
            for other, subjects in collection.items():
                if other != assembly:
                    for (frame, subject), matches in subjects.items():
                        for _, spans in matches:
                            for q0, q1, _, _ in spans:
                                a, b = frame + 3 * q0, frame + 3 * q1
                                if possible[a:b].any():
                                    protected[a:b] = True
                                    vetoes.add((other, subject, frame, a, b))
    # Mask whole codons only. An alternate-frame match or credible competing
    # exon protects the original bases even if other subjects skip this region.
    mask = np.zeros(length, dtype=bool)
    for a, b in _ranges((bridges >= quorum) & ~protected):
        a, b = (a + 2) // 3 * 3, b // 3 * 3
        if b > a and b - a >= args.min_trim_length_homology_internal:
            mask[a:b] = True
    windows = _ranges(supported)
    internal = (
        float(supported[windows[0][0] : windows[-1][1]].mean()) if windows else 0.0
    )
    full = float(supported.sum()) / length if length else 0.0
    flags = []
    # Low coverage describes uncertainty. Report the surviving weak spans even
    # when other evidence protects them from a mask (e.g. a rare exon).
    terminal_review = []
    internal_review = []
    if windows:
        terminal_review = [
            (a, b)
            for a, b in ((0, windows[0][0]), (windows[-1][1], length))
            if b > a and b - a >= args.min_trim_length_homology_external
        ]
        internal_review = [
            (a, b)
            for a, b in _ranges(~(supported | mask))
            if windows[0][0] < a < b < windows[-1][1]
            and b - a >= args.min_trim_length_homology_internal
        ]
    if terminal_review:
        flags.append("unassessed_terminal_extension")
    if internal_review:
        flags.append("internal_below_peer_quorum")
    if "*" in _translate(seq)[:-1]:
        flags.append("internal_stop")
    if length % 3:
        flags.append("partial_terminal_codon")
    if (shifted | ref_shift).any():
        flags.append("alternative_frame_hit")
    assessed = available >= quorum
    passed = full >= args.min_homology_full and internal >= args.min_homology_internal
    if not assessed:
        flags.append("insufficient_peer_samples")
    if not passed:
        flags.append("low_independent_coverage")
    # Rare transfer or paralog lineages may genuinely occur in only two samples.
    # A substantial local match is enough to preserve such a copy for review.
    peer_blocks = _ranges(counts > 0)
    restricted = not passed and any(b - a >= min(75, length) for a, b in peer_blocks)
    if restricted:
        flags.append("lineage_restricted_homology")
    # A reference-only or disrupted homolog remains available for review.
    keep = bool(
        length and (not assessed or passed or restricted or ref.any() or shifted.any())
    )
    trimmed = _ranges(mask)
    info = dict(
        supported_nt=int(supported.sum()),
        reference_nt=int((ref > 0).sum()),
        retained=keep,
        masked=trimmed,
        supported=windows,
        terminal_review_intervals=terminal_review,
        internal_review_intervals=internal_review,
        reference=_ranges(ref > 0),
        alternate_frame=_ranges(shifted | ref_shift),
        flags=flags,
        peers=hits,
        mask_veto_hits=sorted(vetoes),
        reference_hits=ref_hits,
        full_coverage=full,
        internal_coverage=internal,
    )
    return info


def _reference_context(prepared, root=None):
    """Keep genome-coordinate sources distinct from transcript-coordinate annotations."""
    context = {}
    code_by_assembly = {}
    if manifest := prepared.get("sample_manifest"):
        path = Path(manifest)
        # A relocated alignment may only have the frozen coverage copy.
        # Use it only for a missing source and enforce the same digest below.
        if root and not path.exists():
            name = "samples.tsv.gz" if path.suffix == ".gz" else "samples.tsv"
            path = root / "coverage" / name
            if not path.is_file():
                raise TwigError(
                    f"Missing sample manifest {manifest}. Copy the original to {path} for a relocated run."
                )
        if digest_file(path) != prepared["sample_manifest_sha256"]:
            raise TwigError("Prepared sample manifest checksum changed")
        for row in _sample_rows(path, set()):
            code_by_assembly[row["assembly"]] = row.get("genetic_code") or "1"
    for assembly, files in prepared.get("assemblies", {}).items():
        kind = prepared.get("source_kind", {}).get(assembly, "unspecified")
        if kind == "unspecified" and "genome" in files and "gff" in files:
            kind = "genome"
        context[assembly] = {
            "source_kind": kind,
            "genetic_code": code_by_assembly.get(assembly, "1"),
            "genome": files.get("genome") if kind == "genome" else None,
            "gff": files.get("gff"),
        }
    return context


def trim_homolog_blocks(input_path: Path, args) -> tuple[Path, dict]:
    """Mask supported query insertions and score CDS alternatives independently by assembly.

    Args
    ----
    input_path : Path
        Selected CDS FASTA, oriented 5′ to 3′ for the standard nuclear code.
    args : argparse.Namespace
        align-pre thresholds, parent map, optional prepared dataset and output prefix.

    Returns
    -------
    tuple of Path and dict
        Trimmed CDS FASTA with a source-coordinate crosswalk and homolog coverage ranking by header.

    Raises
    ------
    TwigError
        If a assembly or reference cannot be verified, inputs are invalid or DIAMOND fails.
    OSError
        If evidence or sequence files cannot be accessed.
    """
    prefix = args.outpath
    if (
        args.min_homology_coverage < 1
        or args.mem_length < 1
        or min(
            args.min_trim_length_homology_internal,
            args.min_trim_length_homology_external,
        )
        < 0
        or not all(
            0 <= x <= 1 for x in (args.min_homology_full, args.min_homology_internal)
        )
    ):
        raise TwigError("Invalid homolog-blocks trimming thresholds")
    seqs = dict(_unique_fasta(input_path))
    parents = (
        _read_parent_map(args.isoform_parent_map) if args.isoform_parent_map else {}
    )
    samples, targets, ends = {}, defaultdict(list), {}
    prepared = (
        upgrade_receipt(json.loads((args.prepared / "prepare.json").read_text()))
        if args.prepared
        else {}
    )
    context = _reference_context(prepared, getattr(args, "prepared", None))
    mapping = {
        s: m["sample"] for s, m in prepared.get("assembly_identities", {}).items()
    }
    policy = getattr(args, "fragment_policy", "original")
    reviewed = policy in {"reviewed", "reviewed-short"}
    cache = getattr(args, "hit_cache", None)
    for name, seq in seqs.items():
        token = name.split()[0]
        assembly = parents[token][0] if token in parents else None
        if not assembly and "__" in token:
            assembly = token.partition("__")[0]
        if not assembly and args.assembly_delim:
            try:
                assembly = args.assembly_delim_join.join(
                    token.split(args.assembly_delim)[i]
                    for i in args.assembly_delim_idxs
                )
            except IndexError as exc:
                raise TwigError(
                    f"Cannot extract a assembly label from {token}"
                ) from exc
        if not assembly or (
            prepared and assembly not in prepared.get("assemblies", {})
        ):
            raise TwigError(
                f"{token}: supply sample-scoped IDs, --assembly-delim or a matching parent map"
            )
        if not seq or re.search(r"[^ACGTRYSWKMBDHVNU]", seq, re.I):
            raise TwigError(
                f"{token}: homolog-blocks requires nonempty unaligned nucleotide CDSs"
            )
        samples[name] = assembly
        if context.get(assembly, {}).get("genetic_code", "1") != "1":
            raise TwigError(
                f"{assembly}: homolog-blocks currently supports nuclear genetic code 1"
            )
        translation = _translate(seq.upper().replace("U", "T"))
        intact = len(seq) % 3 == 0 and "*" not in translation[:-1]
        ends[(mapping.get(assembly, assembly), token)] = (
            intact and translation.startswith("M"),
            intact and translation.endswith("*"),
        )
        protein = translation.replace("*", "X")
        if protein.strip("X"):
            targets[protein].append((mapping.get(assembly, assembly), token))
    out = Path(f"{prefix}.tmp.trimmed.nt.fa")
    evidence = dict(
        method="homolog-blocks",
        version=_VERSION,
        coordinates="zero-based, half-open input CDS",
        sequences={},
        source_sha256=digest_file(Path(__file__)),
        review_sha256=digest_file(Path(__file__).with_name("fragment_review.py")),
        sample_references=context,
    )
    evidence["fragment_policy"] = policy
    if reviewed:
        evidence["interval_alignment_sha256"] = digest_file(
            Path(__file__).with_name("interval_alignment.py")
        )
    proteins = {key: p for p, ids in targets.items() for key in ids} if reviewed else {}
    external = prepared.get("external_reference")
    projections = {}
    core_first = False
    if locus := getattr(args, "locus_evidence", None):
        evidence_input = json.loads(locus.read_text())
        projections = evidence_input["records"]
        core_first = bool(evidence_input.get("core_first"))
        if prepared.get("reference_targets") or any(
            r["placements"] for r in projections.values()
        ):
            external = None
    with TemporaryDirectory(dir=prefix.parent) as scratch, ExitStack() as handles:
        index = None
        if coords := prepared.get("validated_coordinates"):
            index = handles.enter_context(closing(_open_index(args.prepared, coords)))
            evidence["validated_coordinates"] = coords
        work = Path(scratch)
        query = work / "queries.fa"
        keys = list(
            dict.fromkeys(seq.upper().replace("U", "T") for seq in seqs.values())
        )
        indices = {s: i for i, s in enumerate(keys)}
        with query.open("w") as f:
            for i, seq in enumerate(keys):
                for frame in range(3):
                    aa = _translate(seq[frame:]).replace("*", "X")
                    if aa.strip("X"):
                        f.write(f">{i}_{frame}\n{aa}\n")
        peer_hits = ref_hits = None
        if targets and query.stat().st_size:
            db, source, hitfile = (
                work / "family.dmnd",
                work / "family.fa",
                work / "peer-hits.tsv",
            )
            with source.open("w") as f:
                for i, protein in enumerate(targets):
                    f.write(f">{i}\n{protein}\n")
            _command(
                "makedb",
                "--ignore-warnings",
                "--quiet",
                "--threads",
                "1",
                "--in",
                source,
                "--db",
                db,
            )
            _search(
                query,
                db,
                hitfile,
                False,
                cache,
                digest_file(source) if cache else None,
                fixed_seeds=reviewed,
            )
            peer_hits = _hit_reader(
                handles.enter_context(hitfile.open("rb")),
                list(targets.values()),
                None,
                args.mem_length,
                ends,
                len(keys),
            )
        if external and query.stat().st_size:
            pin = external["files"]["pep"]
            db = _external_db(
                Path(pin["path"]),
                pin["sha256"],
                args.reference_cache or prefix.parent / ".twig-reference-cache",
            )
            hitfile = work / "reference-hits.tsv"
            _search(
                query, db, hitfile, True, cache, pin["sha256"], fixed_seeds=reviewed
            )
            ref_hits = _hit_reader(
                handles.enter_context(hitfile.open("rb")),
                None,
                external["assembly"],
                args.mem_length,
                {},
                len(keys),
            )
            evidence["external_reference"] = {"assembly": external["assembly"], **pin}
        evidence["query_ids"] = {
            name: indices[s.upper().replace("U", "T")] for name, s in seqs.items()
        }
        evidence["subject_ids"] = list(targets.values())
        evidence["diamond_version"] = _command("version")
        ranking = {}
        all_samples = {mapping.get(t, t) for t in samples.values()}
        with (
            out.open("w") as f,
            Path(f"{prefix}.trim_info").open("w", newline="") as info,
        ):
            writer = csv.writer(info, delimiter=";", lineterminator="\n")
            writer.writerow(_INFO)
            for name, sequence in seqs.items():
                seq = sequence.upper().replace("U", "T")
                i, assembly = indices[seq], samples[name]
                biological = mapping.get(assembly, assembly)
                peers, peer_traces = peer_hits(i) if peer_hits else ({}, ())
                refs, ref_traces = ref_hits(i) if ref_hits else ({}, ())
                report = _classify(
                    seq,
                    peers,
                    refs,
                    biological,
                    args,
                    len(all_samples) - 1,
                )
                kind = context.get(assembly, {}).get("source_kind", "unspecified")
                traces = [*peer_traces, *ref_traces]
                report["fragment_review"] = _review_fragments(
                    seq,
                    report,
                    traces,
                    biological,
                    args.min_homology_coverage,
                    bool(kind == "genome" and context[assembly]["genome"]),
                    args.min_trim_length_homology_internal,
                    args.min_trim_length_homology_external,
                )
                if index is not None and assembly in coords["validation_runs"]:
                    _project_fragments(
                        index, assembly, name, seq, report["fragment_review"]
                    )
                parent = parents.get(name.split()[0])
                # Comparative absence alone cannot invalidate an exon in the
                # query's own genome. Leave the bases for coordinate/splice review.
                if (
                    kind == "genome"
                    and context[assembly]["genome"]
                    and report["masked"]
                ):
                    report["genome_review_intervals"] = report["masked"]
                    report["masked"] = []
                    report["flags"].append("check_own_genome_and_splice_junctions")
                if reviewed:
                    _reviewed_mask(report, _translate(seq), peers, biological, proteins)
                if policy == "reviewed-short":
                    _short_masks(
                        report,
                        seq,
                        traces,
                        biological,
                        args.min_homology_coverage,
                        native=kind == "genome"
                        or (
                            index is not None and assembly in coords["validation_runs"]
                        ),
                    )
                if core_first and report["alternate_frame"]:
                    from twig.seqlab.core_frames import _peer_blocks

                    # Preserve the scored panel before isoform selection. Summary
                    # coverage mixes all frames, so it cannot adjudicate a local hit.
                    report["peer_blocks"] = _peer_blocks(report, peers)
                if projections:
                    row = projections[name.split()[0]]
                    _protect_mapped_codons(report, row, len(seq), args.mem_length)
                kept = np.ones(len(seq), dtype=bool)
                for a, b in report["masked"]:
                    kept[a:b] = False
                report["retained_intervals"] = _ranges(kept)
                trimmed = "".join(
                    sequence[a:b] for a, b in report["retained_intervals"]
                )
                report["trimmed_cds_sha256"] = hashlib.sha256(
                    trimmed.upper().encode()
                ).hexdigest()
                f.write(f">{name}\n{trimmed}\n")
                nmasked = sum(b - a for a, b in report["masked"])
                ninfo = sum(c != "N" for a, b in report["masked"] for c in seq[a:b])
                writer.writerow(
                    [
                        name,
                        len(seq),
                        len(seq) - nmasked,
                        nmasked,
                        ninfo,
                        report["internal_coverage"],
                        report["full_coverage"],
                        str(report["retained"]).lower(),
                        "homolog-blocks",
                    ]
                )
                ranking[name] = (
                    report["supported_nt"],
                    report["reference_nt"],
                    report["full_coverage"],
                )
                report.update(
                    assembly=assembly,
                    **({"sample": biological} if mapping else {}),
                    source_kind=kind,
                    parent=parent,
                )
                evidence["sequences"][name] = report
    if policy == "reviewed-short":
        checks = [
            call
            for entry in evidence["sequences"].values()
            for call in entry["fragment_review"]
            if "short_review" in call
        ]
        logger.info(
            "Short interval review trimmed {} of {} candidates. Original coordinates and stop evidence are in {}.homolog-blocks.json.",
            sum(call["applied"] for call in checks),
            len(checks),
            prefix,
        )
    outfile = Path(f"{prefix}.homolog-blocks.json")
    _atomic_json(outfile, evidence)
    review_table = Path(f"{prefix}.fragment-review.tsv")
    fields = (
        "sequence_id",
        "assembly",
        "kind",
        "start0",
        "end0",
        "decision",
        "reason",
        "proposed_start0",
        "proposed_end0",
        "already_masked_nt",
        "concordant_samples",
        "supporting_subjects",
        "partial_or_domain_hits",
        "alternate_frame_hits",
        "own_genome_status",
        "own_genome_intervals",
    )
    with TemporaryDirectory(dir=prefix.parent) as scratch:
        tmp = Path(scratch) / "review.tsv"
        with tmp.open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(fields)
            for name, row in evidence["sequences"].items():
                for decision in row["fragment_review"]:
                    a, b = decision["interval"]
                    masked_nt = sum(
                        max(0, min(b, y) - max(a, x)) for x, y in row["masked"]
                    )
                    writer.writerow(
                        [
                            name,
                            row["assembly"],
                            decision["kind"],
                            a,
                            b,
                            decision["decision"],
                            decision["reason"],
                            *(decision["proposed_mask"] or ["", ""]),
                            masked_nt,
                            len({x[0] for x in decision["concordant_hits"]}),
                            len(decision["supported_hits"]),
                            len(decision["partial_or_domain_hits"]),
                            len(decision["alternate_frame_hits"]),
                            decision.get("own_genome", {}).get("status", "unassessed"),
                            json.dumps(decision["own_genome"], sort_keys=True)
                            if "own_genome" in decision
                            else "",
                        ]
                    )
        tmp.replace(review_table)
    capture_artifact(review_table, "fragment_review")
    capture_artifact(outfile, "homolog_block_evidence")
    record_event(
        "homolog_blocks",
        "metrics",
        method_version=_VERSION,
        coordinates=evidence["coordinates"],
    )
    return out, ranking


def _protect_mapped_codons(report, row, length, minimum):
    """Only veto independently proposed masks, without increasing the study quorum."""
    report["locus_flags"] = row["flags"]
    if row["support"] == "review":
        return
    protected = []
    for target, placement in row["placements"].items():
        if target not in row.get("votes", {}):
            continue
        for start, end in placement.get("query_blocks", []):
            if 0 <= start < end and end * 3 <= length and end - start >= minimum:
                protected.append([target, start * 3, end * 3])
    if not protected:
        return
    report["projected_support"] = protected
    support = np.zeros(length, dtype=bool)
    for _, start, end in protected:
        support[start:end] = True
    report["reference_nt"] = int(support.sum())
    report["reference"] = _ranges(support)
    # Match the existing isolated-homolog policy without treating projected
    # positions as peer samples or increasing the independent coverage fraction.
    report["retained"] = True
    # Keep the complete proposed interval if the hit crosses its boundary.
    # Subtracting individual codons could manufacture short unsupported masks.
    report["masked"] = [
        (a, b)
        for a, b in report["masked"]
        if not any(x < b and y > a for _, x, y in protected)
    ]
    for proposal in report.get("fragment_review", []):
        if proposal["applied"]:
            a, b = proposal["proposed_mask"]
            if not any(x < b and y > a for x, y in report["masked"]):
                proposal.update(
                    original_reason=proposal["reason"],
                    applied=False,
                    decision="keep",
                    reason="projected_protein_support",
                )
