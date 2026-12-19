#!/usr/bin/env python

"""Run MACSE codon-aware CDS alignment."""

from __future__ import annotations

import csv
import re
import subprocess
import sys
from copy import copy
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Sequence

from loguru import logger

from twig.seqlab.alignment_products import _start_stage
from twig.locus.annotation import _unique_fasta
from twig.seqlab.enrichment_options import _validate_cds
from twig.utils.exceptions import TwigError
from twig.utils.logger_setup import set_log_level
from twig.utils.provenance import (
    capture_artifact,
    provenance_workflow,
    record_event,
    record_stage,
    run_command,
)
from twig.utils.legacy import DictReader


BIN = Path(sys.prefix) / "bin"
BIN_MACSE = str(BIN / "macse")


class _EnrichmentFailed(TwigError):
    """Native enrichment failed before any candidate sequence validation."""


class _BackboneChanged(TwigError):
    """An enrichment result failed to preserve the original backbone columns."""


def _parse_fasta_records(inpath: Path) -> list[tuple[str, str]]:
    """Return FASTA records in input order."""
    return list(_unique_fasta(inpath))


def _load_seq_lr_selectors(seq_lr_args: Sequence[str]) -> list[str]:
    """Resolve less-reliable selectors from inline args or a selector file."""
    if len(seq_lr_args) == 1:
        candidate = Path(seq_lr_args[0])
        if candidate.exists() and candidate.is_file():
            selectors: list[str] = []
            with candidate.open("r") as datain:
                for raw_line in datain:
                    line = raw_line.strip()
                    if not line or line.startswith("#"):
                        continue
                    selectors.append(line)
            return selectors
    return list(seq_lr_args)


def _split_records_by_selectors(
    records: Sequence[tuple[str, str]],
    selectors: Sequence[str],
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """Partition FASTA records into reliable and less-reliable sets."""
    try:
        patterns = [re.compile(pattern) for pattern in selectors]
    except re.error as exc:
        raise TwigError(f"invalid --seq-lr regex pattern: {exc}") from exc

    reliable_records: list[tuple[str, str]] = []
    less_reliable_records: list[tuple[str, str]] = []
    for name, seq in records:
        if any(pattern.search(name) for pattern in patterns):
            less_reliable_records.append((name, seq))
        else:
            reliable_records.append((name, seq))
    return reliable_records, less_reliable_records


def _write_fasta_records(records: Sequence[tuple[str, str]], outpath: Path) -> Path:
    """Write FASTA records to disk in their current order."""
    with outpath.open("w") as out:
        for name, seq in records:
            out.write(f">{name}\n{seq}\n")
    return outpath


_MASK = str.maketrans(dict.fromkeys("RYSWKMBDHV", "N"))


def _masked_file(records, path):
    return _write_fasta_records(
        [(h, s.upper().translate(_MASK)) for h, s in records], path
    )


def _restore_bases(name, source, aligned):
    """Project the original calls only after matching the submitted MACSE input."""
    source = source.upper().replace("-", "").replace("!", "")
    expected = source.translate(_MASK)
    observed = aligned.upper().replace("-", "").replace("!", "")
    if expected != observed:
        pos = next(
            (i for i, (a, b) in enumerate(zip(expected, observed)) if a != b),
            min(len(expected), len(observed)),
        )
        raise TwigError(
            f"MACSE changed input bases for {name} at CDS position {pos+1}: expected {expected[pos:pos+1] or '<end>'}, observed {observed[pos:pos+1] or '<end>'}"
        )
    if expected == source:
        return aligned
    # Alignment gaps and MACSE frame markers consume no source nucleotide.
    bases = iter(source)
    return "".join(base if base in "-!" else next(bases) for base in aligned)


def _get_tmp_aa_path(outpath: Path) -> Path:
    """Return the temporary amino-acid path MACSE writes alongside the CDS output."""
    return Path(f"{outpath}.tmp.aa.fa")


def build_macse_align_cmd(
    cds_fasta: Path,
    outpath: Path,
    max_iter: int,
    seq_lr_fasta: Path | None = None,
) -> list[str]:
    """Build the MACSE `alignSequences` command.

    Args:
        cds_fasta: FASTA file passed to MACSE as the reliable `-seq` input.
        outpath: Output path for the aligned nucleotide FASTA.
        max_iter: Maximum number of MACSE refinement iterations.
        seq_lr_fasta: Optional FASTA file passed to MACSE as `-seq_lr`.

    Returns:
        The command tokens to execute with ``subprocess.run``.
    """
    cmd = [
        BIN_MACSE,
        "-prog",
        "alignSequences",
        "-seq",
        str(cds_fasta),
    ]
    if seq_lr_fasta is not None:
        cmd.extend(["-seq_lr", str(seq_lr_fasta)])
    cmd.extend(
        [
            "-out_NT",
            str(outpath),
            "-out_AA",
            str(_get_tmp_aa_path(outpath)),
            "-max_refine_iter",
            str(max_iter),
        ]
    )
    return cmd


def call_macse_align(
    cds_fasta: Path,
    outpath: Path,
    max_iter: int,
    verbose: bool,
    seq_lr_fasta: Path | None = None,
) -> int:
    """Run MACSE `alignSequences` on reliable and optional less-reliable CDS inputs.

    Args:
        cds_fasta: FASTA file containing reliable CDS sequences.
        outpath: Path where the aligned nucleotide FASTA will be written.
        max_iter: Maximum number of MACSE refinement iterations.
        verbose: If ``True``, stream MACSE stderr to the terminal.
        seq_lr_fasta: Optional FASTA file containing less-reliable sequences for
            MACSE's ``-seq_lr`` input.

    Returns:
        The MACSE subprocess return code.

    Raises:
        TwigError: If the MACSE subprocess exits with a non-zero return code.
    """
    with TemporaryDirectory(prefix=".twig-joint-", dir=outpath.parent) as work:
        tmp = Path(work)
        source = {}
        paths = []
        for index, path in enumerate((cds_fasta, seq_lr_fasta)):
            if path is None:
                continue
            records = _parse_fasta_records(path)
            for header, sequence in records:
                name = header.split()[0]
                if name in source:
                    raise TwigError(f"Repeated MACSE input ID: {name}")
                source[name] = sequence.upper()
            paths.append(_masked_file(records, tmp / f"input{index}.fa"))
        nt = tmp / "aligned.nt.fa"
        cmd = build_macse_align_cmd(
            paths[0], nt, max_iter, paths[1] if len(paths) > 1 else None
        )
        logger.debug(" ".join(cmd))
        proc = run_command(
            cmd,
            stdout=subprocess.PIPE,
            stderr=sys.stderr if verbose else subprocess.PIPE,
            text=True,
            check=False,
        )
        if proc.returncode or not nt.is_file():
            raise TwigError(
                (proc.stderr or "") + (proc.stdout or "") or "Missing MACSE alignment"
            )
        output = _parse_fasta_records(nt)
        if {h.split()[0] for h, _ in output} != source.keys():
            raise TwigError("MACSE alignment IDs differ from the submitted CDS")
        restored = [
            (h, _restore_bases(h, source[h.split()[0]], seq)) for h, seq in output
        ]
        if restored != output:
            _write_fasta_records(restored, nt)
        nt.replace(outpath)
    record_stage(outpath, "alignment")
    return proc.returncode


def _profile_records(path, *, aligned):
    """Validate unique FASTA IDs and the alphabet/width used for enrichment."""
    records = {}
    alphabet = set("ACGTRYSWKMBDHVN" + ("-!" if aligned else ""))
    for header, seq in _parse_fasta_records(path):
        name = header.split(maxsplit=1)[0] if header else ""
        if not name or name in records or not seq or set(seq.upper()) - alphabet:
            raise TwigError(f"{path}: invalid sequence or repeated FASTA ID {name!r}")
        records[name] = seq.upper()
    lengths = {len(seq) for seq in records.values()}
    if not records or (aligned and (len(lengths) != 1 or next(iter(lengths)) % 3)):
        raise TwigError(
            f"{path}: expected a nonempty FASTA with complete codon columns"
        )
    return records


def _profile_outcomes(table, expected):
    """Read MACSE's tested-copy table, checking every input has one decision."""
    outcomes = {}
    with table.open(newline="") as stream:
        rows = DictReader(stream, delimiter=";")
        if not {"name", "added"} <= set(rows.fieldnames or []):
            raise TwigError(f"{table}: missing MACSE tested-sequence fields")
        for row in rows:
            if (
                None in row
                or None in row.values()
                or row["name"] in outcomes
                or row["added"] not in {"yes", "no"}
            ):
                raise TwigError(f"{table}:{rows.line_num}: invalid sequence decision")
            outcomes[row["name"]] = row
    if outcomes.keys() != expected.keys():
        raise TwigError("MACSE tested-sequence table disagrees with the additions")
    return outcomes


def _profile_codon_key(codon: str) -> str:
    """Treat MACSE's equivalent positions for markers in a partial codon alike."""
    return codon.replace("!", "") if "-" not in codon else codon


def _verify_profile(backbone, additions, aligned, outcomes, allow_insertions):
    """Verify copy identities and locate original columns and changed markers."""
    added = {name for name, row in outcomes.items() if row["added"] == "yes"}
    if aligned.keys() != backbone.keys() | added:
        raise TwigError("MACSE profile output IDs disagree with its tested copies")
    names = tuple(backbone)
    old_width = len(backbone[names[0]])
    new_width = len(aligned[names[0]])
    original_positions = []
    marker_restorations = {}
    original_position = 0
    for position in range(0, new_width, 3):
        column = tuple(aligned[name][position : position + 3] for name in names)
        original = tuple(
            backbone[name][original_position : original_position + 3] for name in names
        )
        if original_position < old_width and all(
            _profile_codon_key(old) == _profile_codon_key(new)
            for old, new in zip(original, column)
        ):
            # MACSE can reposition `!` inside a codon. Restore the input's exact
            # spelling after proving that its bases stayed in the same column.
            for name, old, new in zip(names, original, column):
                if old != new:
                    marker_restorations.setdefault(name, {})[position] = (old, new)
            original_positions.append(position)
            original_position += 3
        elif not allow_insertions or any(codon != "---" for codon in column):
            raise _BackboneChanged(
                "MACSE profile addition changed the original backbone columns "
                f"at output codon {position // 3 + 1} "
                f"(matched {original_position // 3} original codons)"
            )
    if original_position != old_width:
        raise _BackboneChanged(
            "MACSE profile addition changed the original backbone columns "
            f"(matched {original_position // 3} of {old_width // 3} original codons)"
        )
    gaps_and_frameshifts = str.maketrans("", "", "-!")
    for name in added:
        if aligned[name].translate(gaps_and_frameshifts) != additions[name]:
            raise TwigError(f"MACSE profile addition changed input bases for {name}")
    return original_positions, marker_restorations


# Fewer additions than this run in one MACSE call: one JVM start per copy
# costs more than the parallel placement saves.
_PARALLEL_MIN_ADDITIONS = 8


def _run_enrichment(
    tmp, backend_path, reliable, less_reliable, heap, insertions, outputs, n_backbone
):
    """Run one MACSE enrichAlignment call and fail on a missing or empty result."""
    nt, aa, tested = outputs
    # Slurm memory is independent of the Conda launcher's JVM ceiling.
    # Ask Java to report heap exhaustion even if MACSE swallows the error.
    jvm = [f"-Xmx{heap}g", "-XX:+ExitOnOutOfMemoryError"] if heap else []
    command = [BIN_MACSE, *jvm, "-prog", "enrichAlignment", "-align", str(backend_path)]
    reliable_file = _masked_file(reliable or less_reliable, tmp / "reliable.fa")
    command.extend(["-seq", str(reliable_file)])
    if reliable and less_reliable:
        less_reliable_file = _masked_file(less_reliable, tmp / "less-reliable.fa")
        command.extend(["-seq_lr", str(less_reliable_file)])
    elif less_reliable:
        # MACSE 2.07 requires a nonempty -seq for enrichment. With all
        # additions tagged, apply its LR default costs to that input.
        command.extend(["-fs", "10", "-fs_term", "7", "-stop", "17"])
    if not insertions:
        command.append("-fixed_alignment_ON")
    command.extend(
        ["-out_NT", str(nt), "-out_AA", str(aa), "-out_tested_seq_info", str(tested)]
    )
    proc = run_command(command, capture_output=True, text=True, check=False)
    if proc.returncode or not (nt.is_file() and tested.is_file()):
        capture_artifact(tested, "profile_tested_sequences")
        # Preserve both streams in provenance. Progress-only output can
        # otherwise obscure which step and how many additions failed.
        detail = ((proc.stderr or "") + "\n" + (proc.stdout or "")).strip()
        detail = next(
            (line for line in detail.splitlines() if "OutOfMemoryError" in line),
            detail[-500:] or "missing output",
        )
        raise _EnrichmentFailed(
            f"MACSE enrichAlignment exit={proc.returncode}, backbone={n_backbone}, "
            f"additions={len(reliable) + len(less_reliable)}, "
            f"progress_marks={(proc.stdout or '').count('+')}: {detail}"
        )


def _write_outcomes(outcomes, path):
    """Write merged MACSE copy decisions in MACSE's own semicolon format."""
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=list(next(iter(outcomes.values()))),
            delimiter=";",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(outcomes.values())


def _merge_enrichments(backbone, chunks):
    """Merge per-chunk enrichments of one fixed backbone into one alignment.

    Parameters
    ----------
    backbone : dict
        Masked backbone rows, all of one width in complete codons.
    chunks : list of tuple
        ``(aligned, positions)`` per chunk: the verified MACSE output rows and
        the output codon offsets holding each original backbone codon.

    Returns
    -------
    dict
        Backbone rows followed by every added copy. Original backbone codons
        keep their order. Insertion columns from different chunks between the
        same two backbone codons are kept side by side, each gapped in the rows
        of the other chunks, so no chunk's placement is altered.
    """
    names = list(backbone)
    width = len(backbone[names[0]]) // 3
    merged = {name: [] for name in names}
    owner = {}
    for c, (aligned, _) in enumerate(chunks):
        for name in aligned:
            if name not in backbone:
                owner[name] = c
                merged[name] = []
    for k in range(width + 1):
        # Collect each chunk's insertion block ahead of backbone codon k.
        for c, (aligned, positions) in enumerate(chunks):
            start = positions[k - 1] + 3 if k else 0
            end = positions[k] if k < width else len(next(iter(aligned.values())))
            if end <= start:
                continue
            for name, row in merged.items():
                row.append(
                    aligned[name][start:end]
                    if owner.get(name) == c
                    else "-" * (end - start)
                )
        if k < width:
            for name, row in merged.items():
                if name in owner:
                    aligned, positions = chunks[owner[name]]
                    row.append(aligned[name][positions[k] : positions[k] + 3])
                else:
                    row.append(backbone[name][3 * k : 3 * k + 3])
    return {name: "".join(row) for name, row in merged.items()}


def _parallel_enrichment(
    tmp, backbone, backend_path, additions, selectors, heap, insertions, workers
):
    """Place each added copy on the same backbone in separate MACSE calls."""
    from concurrent.futures import ThreadPoolExecutor

    def place(c, name):
        work = tmp / f"chunk-{c}"
        work.mkdir()
        nt, aa, tested = work / "nt.fa", work / "aa.fa", work / "tested.csv"
        chunk = {name: additions[name]}
        reliable, less_reliable = _split_records_by_selectors(
            list(chunk.items()), selectors
        )
        _run_enrichment(
            work,
            backend_path,
            reliable,
            less_reliable,
            heap,
            insertions,
            (nt, aa, tested),
            len(backbone),
        )
        aligned = _profile_records(nt, aligned=True)
        outcomes = _profile_outcomes(tested, chunk)
        positions, _ = _verify_profile(backbone, chunk, aligned, outcomes, insertions)
        return aligned, positions, outcomes

    # MACSE is a separate JVM per call, so threads only wait on subprocesses.
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(lambda x: place(*x), enumerate(additions)))
    outcomes = {}
    for _, _, chunk_outcomes in results:
        outcomes.update(chunk_outcomes)
    logger.info(
        "Placed {} copies on the backbone in parallel MACSE calls ({} workers)",
        len(additions),
        workers,
    )
    return _merge_enrichments(backbone, [(a, p) for a, p, _ in results]), outcomes


def _align_to_backbone(
    args, backbone_path, allow_insertions, project, *, stage_snapshot=True
):
    """Run and validate exploratory MACSE enrichment before publishing the FASTA."""
    if args.max_refine_iter != -1:
        raise TwigError("--max-refine-iter is for joint alignment")
    if not backbone_path.is_file():
        raise TwigError(f"Backbone alignment is unavailable: {backbone_path}")
    receipt = args.outpath.with_suffix(args.outpath.suffix + ".additions.tsv")
    originals = {backbone_path.resolve(), args.input.resolve()}
    if {args.outpath.resolve(), receipt.resolve()} & originals:
        raise TwigError("Choose outputs separate from the backbone and addition inputs")
    if receipt.exists() and not args.force:
        raise TwigError(f"Profile addition report already exists: {receipt}")
    backbone = _profile_records(backbone_path, aligned=True)
    additions = _profile_records(args.input, aligned=False)
    if backbone.keys() & additions.keys():
        raise TwigError("Backbone and addition FASTA IDs must be distinct")
    selectors = _load_seq_lr_selectors(args.seq_lr) if args.seq_lr else []
    reliable, less_reliable = _split_records_by_selectors(
        list(additions.items()), selectors
    )
    if selectors and not less_reliable:
        logger.warning("--seq-lr did not match any profile additions")

    with TemporaryDirectory(prefix=".twig-profile-", dir=args.outpath.parent) as work:
        tmp = Path(work)
        nt, aa, tested = (
            tmp / "aligned.nt.fa",
            tmp / "aligned.aa.fa",
            tmp / "tested.csv",
        )
        masked_backbone = {n: s.translate(_MASK) for n, s in backbone.items()}
        backend_path = _write_fasta_records(
            list(masked_backbone.items()), tmp / "backbone.fa"
        )
        heap = getattr(args, "enrichment_heap_gb", 0)
        workers = getattr(args, "enrichment_workers", 0) or 1
        insertions = allow_insertions or project
        if workers > 1 and len(additions) >= _PARALLEL_MIN_ADDITIONS:
            aligned, outcomes = _parallel_enrichment(
                tmp,
                masked_backbone,
                backend_path,
                additions,
                selectors,
                heap,
                insertions,
                workers,
            )
            _write_outcomes(outcomes, tested)
            capture_artifact(tested, "profile_tested_sequences")
            _write_fasta_records(list(aligned.items()), nt)
        else:
            workers = 1
            _run_enrichment(
                tmp,
                backend_path,
                reliable,
                less_reliable,
                heap,
                insertions,
                (nt, aa, tested),
                len(masked_backbone),
            )
            capture_artifact(tested, "profile_tested_sequences")
            aligned = _profile_records(nt, aligned=True)
            outcomes = _profile_outcomes(tested, additions)
        changed = False
        source_names = getattr(args, "_source_names", {})
        for name in additions.keys() & aligned.keys():
            restored = _restore_bases(
                source_names.get(name, name), additions[name], aligned[name]
            )
            changed |= restored != aligned[name]
            aligned[name] = restored
        try:
            positions, marker_restorations = _verify_profile(
                masked_backbone,
                additions,
                aligned,
                outcomes,
                allow_insertions or project,
            )
        except _BackboneChanged as exc:
            # Enrichment runs in scratch space. Preserve both sides of the
            # comparison before that space is released, even on a strict failure.
            capture_artifact(backbone_path, "original_profile_backbone")
            capture_artifact(nt, "rejected_profile_alignment")
            record_event("profile", "reject_candidate", reason=str(exc))
            raise

        profile_width = len(next(iter(aligned.values())))
        for name, replacements in marker_restorations.items():
            sequence = list(aligned[name])
            for pos, (original, _) in replacements.items():
                sequence[pos : pos + 3] = original
            aligned[name] = "".join(sequence)
        for name in backbone:
            if backbone[name] != masked_backbone[name]:
                aligned[name] = _restore_bases(
                    source_names.get(name, name), backbone[name], aligned[name]
                )
                changed = True
        projected_out = []
        if project:
            aligned = {
                name: "".join(sequence[pos : pos + 3] for pos in positions)
                for name, sequence in aligned.items()
            }
            # An addition consisting entirely of gaps or uncalled bases
            # cannot represent a assembly in the projected alignment.
            for name in additions.keys() & aligned.keys():
                if not set(aligned[name]) & set("ACGT"):
                    projected_out.append(name)
            for name in projected_out:
                aligned.pop(name)
            nt = _write_fasta_records(list(aligned.items()), tmp / "projected.nt.fa")
        elif marker_restorations or changed:
            nt = _write_fasta_records(list(aligned.items()), tmp / "restored.nt.fa")

        report = tmp / receipt.name
        with report.open("x", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(
                stream,
                fieldnames=[
                    *next(iter(outcomes.values())),
                    "retained_in_output",
                    "called_nt_in_output",
                ],
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(
                {
                    **outcomes[name],
                    "retained_in_output": name in aligned,
                    "called_nt_in_output": sum(
                        base in "ACGT" for base in aligned.get(name, "")
                    ),
                }
                for name in additions
            )
        report.replace(receipt)
        capture_artifact(receipt, "profile_addition_report")
        nt.replace(args.outpath)
    if stage_snapshot:
        record_stage(args.outpath, "profile_alignment")
    else:
        # Intermediate opaque IDs belong to the hybrid backend. The final snapshot
        # uses the submitted IDs so no artificial copy exclusions enter the ledger.
        capture_artifact(args.outpath, "hybrid_backend_alignment")
    record_event(
        "profile_alignment",
        "metrics",
        backbone_sequences=len(backbone),
        added=sum(row["added"] == "yes" for row in outcomes.values()),
        tested=len(additions),
        less_reliable_ids=[name for name, _ in less_reliable],
        backbone_columns_verified=True,
        allow_insertions=allow_insertions,
        backend_allowed_insertions=allow_insertions or project,
        enrichment_workers=workers,
        projected=project,
        unprojected_width=profile_width,
        excluded_without_called_nt=sorted(projected_out),
        restored_backbone_markers=[
            dict(
                copy_id=name,
                backend_codon_1based=pos // 3 + 1,
                original=old,
                backend=new,
            )
            for name, replacements in marker_restorations.items()
            for pos, (old, new) in replacements.items()
        ],
    )
    logger.info(f"Profile alignment written to {args.outpath}")
    logger.info(f"Profile addition report written to {receipt}")


@provenance_workflow
def run_align_cds(args, *, guide=None) -> int:
    """Run a joint codon alignment or add sequences to a verified backbone.

    Args
    ----
    args : argparse.Namespace
        Alignment inputs, optional backbone and reliability selectors, and
        the output FASTA. Backbone runs also write an additions table.
    guide : dict, optional
        Verified parent-specific alignment guide from the managed workflow.

    Returns
    -------
    int
        Zero for a successful workflow or a recorded skip of an existing output.

    Raises
    ------
    OSError
        If required input or output paths cannot be accessed.
    TwigError
        If selectors, inputs, or backend results fail validation.
    """
    set_log_level(args.log_level)

    # Bare CDS inputs may lack the evidence needed for a hybrid backbone.
    engine = getattr(args, "engine", None) or (
        "hybrid" if getattr(args, "pre_evidence", None) else "macse"
    )
    args = copy(args)
    args.engine = engine
    _validate_cds(
        {k.replace("_", "-"): v for k, v in vars(args).items()},
        evidence=bool(getattr(args, "pre_evidence", None)),
        manual=bool(getattr(args, "backbone", None)),
    )
    if engine != "mafft-protein" and not Path(BIN_MACSE).exists():
        raise TwigError(f"macse binary not found. Checked: {BIN_MACSE}")

    if not (args.input.exists() and args.input.is_file()):
        raise IOError(f"{args.input} not found")

    if args.input.resolve() == args.outpath.resolve():
        raise TwigError("Choose an alignment output separate from the input CDS")
    if args.outpath.is_dir():
        raise IOError("outpath must be a file path not dir")
    args.outpath.parent.mkdir(exist_ok=True, parents=True)

    receipt = Path(str(args.outpath) + ".engine.json")
    evidence = getattr(args, "pre_evidence", None)
    if engine != "macse":
        sources = {args.input.resolve()}
        if evidence:
            sources.add(evidence.resolve())
        if sources & {args.outpath.resolve(), receipt.resolve()}:
            raise TwigError("Choose outputs separate from the CDS and pretrim evidence")
    # A standalone stage called from Python must never reuse a result
    # produced with different profile constraints at the same path.
    stage_args = args
    if guide is not None:
        if getattr(args, "backbone_strategy", "auto") != "auto":
            raise TwigError("A guided profile merge requires --backbone-strategy auto")
        if engine == "macse":
            raise TwigError("Calibrated profiles require a protein backbone")
        stage_args = copy(args)
        stage_args.family_guide = guide
    complete = _start_stage(stage_args, "cds")
    if complete is None:
        return 0
    backbone = getattr(args, "backbone", None)
    allow_insertions = getattr(args, "allow_backbone_insertions", False)
    project = getattr(args, "project_backbone", False)
    if engine != "macse":
        if backbone or allow_insertions or project:
            raise TwigError("Manual backbone placement requires --engine macse")
        from twig.seqlab.protein_alignment import _align_experimental

        _align_experimental(args, guide=guide)
        complete()
        return 0
    if getattr(args, "pre_evidence", None):
        raise TwigError("--pre-evidence requires a protein or hybrid engine")
    status = _align_macse_mode(args, backbone, allow_insertions, project)
    if args.force and receipt.is_file():
        capture_artifact(receipt, "superseded_engine_receipt")
        receipt.unlink()
    complete()
    return status


def _align_macse_mode(args, backbone, allow_insertions, project):
    if backbone:
        _align_to_backbone(args, backbone, allow_insertions, project)
        return 0
    if allow_insertions or project:
        raise TwigError("Backbone placement options require --backbone")

    records = _parse_fasta_records(args.input)
    if args.seq_lr:
        selectors = _load_seq_lr_selectors(args.seq_lr)
        reliable_records, less_reliable_records = _split_records_by_selectors(
            records,
            selectors,
        )

        record_event(
            "reliability",
            "partition",
            selectors=selectors,
            reliable_ids=[r[0] for r in reliable_records],
            less_reliable_ids=[r[0] for r in less_reliable_records],
        )

        if not less_reliable_records:
            logger.warning(
                "--seq-lr did not match any input records; continuing without "
                "-seq_lr"
            )
        elif not reliable_records:
            raise TwigError(
                "--seq-lr matched every input record; at least one reliable "
                "sequence must remain"
            )
        else:
            logger.info(
                f"[{args.outpath.name}] split {len(records)} records into "
                f"{len(reliable_records)} reliable and "
                f"{len(less_reliable_records)} less-reliable sequences"
            )
            with TemporaryDirectory(
                prefix=f"{args.outpath.name}.seq_lr.",
                dir=args.outpath.parent,
            ) as temp_dir:
                temp_dir_path = Path(temp_dir)
                reliable_fasta = _write_fasta_records(
                    reliable_records,
                    temp_dir_path / "reliable.nt.fa",
                )
                less_reliable_fasta = _write_fasta_records(
                    less_reliable_records,
                    temp_dir_path / "less_reliable.nt.fa",
                )
                call_macse_align(
                    reliable_fasta,
                    args.outpath,
                    args.max_refine_iter,
                    args.verbose,
                    seq_lr_fasta=less_reliable_fasta,
                )
                logger.info(
                    f"[{args.outpath.name}] alignment written to {args.outpath}"
                )
                return 0

    call_macse_align(args.input, args.outpath, args.max_refine_iter, args.verbose)
    logger.info(f"[{args.outpath.name}] alignment written to {args.outpath}")
    return 0


def main() -> int:
    """Run `align-cds` as a module entrypoint.

    Returns:
        The exit code returned by :func:`run_align_cds`.
    """
    from ..cli.subcommands import get_parser_align_cds

    parser = get_parser_align_cds()
    args = parser.parse_args()
    return run_align_cds(args)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        logger.warning("interrupted by user")
    except Exception as exc:
        logger.error(exc)
