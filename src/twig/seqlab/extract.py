"""Derive CDS and protein FASTAs from a genome and its GFF for each sample."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import shutil
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path
from time import monotonic

from loguru import logger

from twig import __version__
from twig.locus.annotation import (
    _annotation,
    _extract,
    _fasta,
    _open,
    _strip_stop,
    _translate,
)
from twig.seqlab.ingest_checks import check_inputs, sheet_files
from twig.seqlab.organelles import filter_supplied, write_report
from twig.seqlab.parent_maps import check_sample as check_parents
from twig.seqlab.sheet_schema import normalize
from twig.seqlab.parent_maps import warning as parent_warning
from twig.seqlab.parent_maps import write_report as write_parent_report
from twig.utils import TwigError, set_log_level
from twig.utils.provenance_schema import _now, digest_file

# Structural problems that make a reconstructed CDS meaningless. Models with
# only phase or convention flags are still written and reported.
_EXCLUDE = {
    "excluded_seqid",
    "organelle_seqid",
    "missing_genome_contig",
    "CDS_out_of_bounds",
    "multi_contig_or_strand_model",
    "overlapping_or_duplicate_CDS",
    "invalid_feature_coordinates_or_strand",
    "duplicate_annotation_id",
}
_PATH_COLUMNS = (
    "pep",
    "cds",
    "gff",
    "annotation",
    "genome",
    "transcripts",
    "id_map",
    "phase_review",
    "validation_manifest",
    "assembler_parent_map",
    "corset_clusters",
    "seqid_map",
)
_MODELS = (
    "assembly",
    "model_id",
    "gene_id",
    "contig",
    "strand",
    "cds_length",
    "protein_length",
    "status",
    "issues",
    "provided_cds",
    "provided_pep",
)


def _digest_all(paths, workers: int) -> dict:
    """Checksum many files at once.

    Parameters
    ----------
    paths : iterable of path-like
        Files to hash; duplicates are hashed once.
    workers : int
        Concurrent reads.

    Returns
    -------
    dict
        Resolved absolute path string to SHA-256 hex digest.
    """
    unique = sorted({str(Path(p).resolve()) for p in paths})
    if not unique:
        return {}
    size = sum(Path(p).stat().st_size for p in unique) / 1e9
    logger.info(
        "Checksumming {} input and output files ({:.1f} GB) with {} workers",
        len(unique),
        size,
        workers,
    )
    started = monotonic()
    digests = {}
    # hashlib releases the GIL while hashing large blocks, so threads overlap
    # disk reads and hashing; most of the time is network file system I/O.
    with ThreadPoolExecutor(max(1, workers)) as pool:
        jobs = {pool.submit(digest_file, Path(p)): p for p in unique}
        step = max(1, len(jobs) // 4)
        for done, job in enumerate(as_completed(jobs), 1):
            digests[jobs[job]] = job.result()
            if done % step == 0 and done < len(jobs):
                logger.info("Checksummed {}/{} files", done, len(jobs))
    logger.info("Checksummed {} files in {:.0f} s", len(unique), monotonic() - started)
    return digests


def _rows(path):
    """Read the manifest without validating columns that later steps own."""
    with _open(path) as stream:
        # The schema module translates old sheet columns itself, with warnings.
        reader = csv.DictReader(stream, delimiter="\t")
        fields = list(reader.fieldnames or [])
        if len(set(fields)) != len(fields):
            raise TwigError(f"{path}: repeated column names")
        rows = []
        for line, row in enumerate(reader, 2):
            if None in row or None in row.values():
                raise TwigError(f"{path}:{line}: malformed sample row")
            rows.append(row)
    if not rows:
        raise TwigError(f"{path}: the sample manifest is empty")
    return fields, rows


def _seqid_map(path):
    """Read a two-column GFF seqid to FASTA seqid table, header optional."""
    aliases = {}
    with _open(path) as stream:
        for number, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                raise TwigError(f"{path}:{number}: expected gff_seqid and fasta_seqid")
            if number == 1 and fields[:2] == ["gff_seqid", "fasta_seqid"]:
                continue
            old, new = fields[0], fields[1]
            if aliases.get(old, new) != new:
                raise TwigError(f"{path}:{number}: conflicting alias for {old}")
            aliases[old] = new
    return aliases


def _attrs(text):
    return dict(f.split("=", 1) for f in text.split(";") if "=" in f)


def _orphan_key(attrs):
    """Name a parentless CDS group by its alias, or by its ID without a part suffix."""
    alias = attrs.get("Alias", "").split(",")[0]
    return alias or re.sub(r"\.CDS\d+$", "", attrs.get("ID", ""))


def _scan(source):
    """Index transcript names and parentless CDS groups in one GFF3 pass."""
    tokens, genes, groups = defaultdict(set), set(), {}
    with _open(source) as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or line.startswith("#"):
                continue
            attrs = _attrs(fields[8])
            if fields[2] == "gene" and attrs.get("ID"):
                genes.add(attrs["ID"])
            elif fields[2] in {"mRNA", "transcript"} and attrs.get("ID"):
                for token in [attrs["ID"], *attrs.get("Alias", "").split(",")]:
                    if token:
                        tokens[token].add(attrs["ID"])
            elif fields[2] == "CDS" and not (
                attrs.get("Parent") or "transcript_id" in fields[8]
            ):
                key = _orphan_key(attrs)
                if not key:
                    continue
                start, end = int(fields[3]), int(fields[4])
                old = groups.get(key)
                groups[key] = (
                    (fields[0], fields[1], fields[6], start, end)
                    if old is None
                    else (*old[:3], min(old[3], start), max(old[4], end))
                )
    return tokens, genes, groups


def _normalize(source, dest, aliases):
    """Write a GFF with FASTA seqids and explicit parents for parentless CDS.

    Some repository exports (for example CoGe) list CDS rows without a Parent
    and without gene or mRNA rows. Such CDS rows are grouped by their Alias;
    an alias naming one existing transcript links to it, otherwise Twig adds
    an mRNA, and a gene unless one exists for the ``-mRNA-N`` stem. Added rows
    carry ``twig_inferred_parent=true``.
    """
    tokens, genes, groups = _scan(source)
    stats = dict(renamed=0, linked_cds=0, inferred_transcripts=0, inferred_genes=0)
    if not aliases and not groups:
        return None
    stems, extents = {}, defaultdict(list)
    for key, extent in groups.items():
        if len(tokens.get(key, ())) == 1:
            continue
        stem = re.sub(r"[-.]mRNA-?\d+$", "", key)
        stem = stem if stem != key else key + ".gene"
        stems[key] = stem
        extents[stem].append(extent)
    emitted = set()

    def rename(seqid):
        return aliases.get(seqid, seqid)

    with _open(source) as inp, gzip.open(dest, "wt", compresslevel=6) as out:
        for line in inp:
            if line.startswith("##FASTA"):
                out.write(line)
                out.writelines(inp)
                break
            if line.startswith("##sequence-region"):
                parts = line.split()
                if len(parts) > 1 and parts[1] in aliases:
                    parts[1] = aliases[parts[1]]
                    line = " ".join(parts) + "\n"
                out.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or line.startswith("#"):
                out.write(line)
                continue
            if fields[0] in aliases:
                fields[0] = aliases[fields[0]]
                stats["renamed"] += 1
            attrs = _attrs(fields[8])
            if fields[2] == "CDS" and not (
                attrs.get("Parent") or "transcript_id" in fields[8]
            ):
                key = _orphan_key(attrs)
                if key in stems and key not in emitted:
                    stem = stems[key]
                    if stem not in genes and stem not in emitted:
                        spans = extents[stem]
                        out.write(
                            "\t".join(
                                [
                                    rename(spans[0][0]),
                                    spans[0][1],
                                    "gene",
                                    str(min(e[3] for e in spans)),
                                    str(max(e[4] for e in spans)),
                                    ".",
                                    spans[0][2],
                                    ".",
                                    f"ID={stem};twig_inferred_parent=true",
                                ]
                            )
                            + "\n"
                        )
                        emitted.add(stem)
                        stats["inferred_genes"] += 1
                    seqid, src, strand, start, end = groups[key]
                    out.write(
                        "\t".join(
                            [
                                rename(seqid),
                                src,
                                "mRNA",
                                str(start),
                                str(end),
                                ".",
                                strand,
                                ".",
                                f"ID={key};Parent={stem};twig_inferred_parent=true",
                            ]
                        )
                        + "\n"
                    )
                    emitted.add(key)
                    stats["inferred_transcripts"] += 1
                if key:
                    parent = next(iter(tokens[key])) if key not in stems else key
                    fields[8] = fields[8].rstrip(";") + f";Parent={parent}"
                    stats["linked_cds"] += 1
            out.write("\t".join(fields) + "\n")
    return stats


def _fill_phases(source, dest, phases):
    """Copy a GFF, writing inferred phases into column 8 of the listed lines."""
    with _open(source) as inp, gzip.open(dest, "wt", compresslevel=6) as out:
        for number, line in enumerate(inp, 1):
            if number in phases:
                fields = line.rstrip("\n").split("\t")
                fields[7] = str(phases[number])
                line = "\t".join(fields) + "\n"
            out.write(line)


def _infer_frame(raw):
    """Return (frame, clean frames): frame 0 unless exactly one other is clean."""
    clean = [o for o in range(3) if "*" not in _strip_stop(_translate(raw[o:]))]
    return (0 if 0 in clean or len(clean) != 1 else clean[0]), clean


# A wrong phase column is reported when it affects at least this many models
# and this share of the sample; scattered partial models stay below both.
_SUSPECT_MIN = 20
_SUSPECT_FRACTION = 0.01


def _coding(model, infer=False):
    """Return phase-trimmed CDS in transcript order with any separate GTF stop.

    When the GFF omits phases, or ``infer`` is set for a GFF whose phase column
    is unreliable, the reading frame of the first CDS row is inferred: frame 0
    is kept unless it has internal stops and exactly one other frame has none.
    The inferred phases are returned for every row.
    """
    features = model["features"]
    raw = "".join(f["sequence"] for f in features)
    missing = infer or any(f["phase"] is None for f in features)
    initial, flag = features[0]["phase"] or 0, ""
    if missing:
        initial, clean = _infer_frame(raw)
        flag = f"phase_inferred_{initial}" if clean else "phase_unresolved"
    coding = raw[initial:]
    stops = sorted(
        model.get("stop_features", []),
        key=lambda f: f["start"],
        reverse=features[0]["strand"] == "-",
    )
    stop = "".join(f.get("sequence", "") for f in stops)
    # GTF can place the stop codon outside CDS; append only a single real stop.
    if (
        len(stop) == 3
        and _translate(stop) == "*"
        and not _translate(coding)[-1:] == "*"
    ):
        coding += stop
    phases = {}
    if missing:
        used = -initial
        for f in features:
            # Phase counts bases to skip before the next complete codon.
            phases[f["line"]] = (3 - used % 3) % 3 if used > 0 else -used
            used += f["end"] - f["start"]
    return coding, initial, flag, phases


def _normal_cds(sequence):
    """Compare CDS without case or a terminal stop codon."""
    sequence = sequence.upper()
    if len(sequence) >= 3 and _translate(sequence[-3:]) == "*":
        sequence = sequence[:-3]
    return sequence


def _normal_pep(sequence):
    """Compare proteins without case or a terminal stop symbol."""
    return sequence.upper().rstrip("*.")


def _provided(path, normal):
    """Hash the provided sequences so comparison does not depend on their IDs."""
    if not path:
        return None
    return {
        hashlib.sha256(normal(sequence).encode()).hexdigest()
        for _, sequence in _fasta(Path(path))
    }


def _match(sequence, digests, normal):
    if digests is None:
        return ""
    digest = hashlib.sha256(normal(sequence).encode()).hexdigest()
    return "identical" if digest in digests else "differs"


def _organelle_rows(name, organelles, on_contig, item, keep):
    """One report row per organelle contig, under its FASTA name when known."""
    aliases = (
        _seqid_map(item["paths"]["seqid_map"]) if "seqid_map" in item["paths"] else {}
    )
    rows = []
    for seqid, (kind, evidence) in sorted(organelles.items()):
        # detect() lists a renamed contig under both names; keep the FASTA one.
        if aliases.get(seqid, seqid) != seqid:
            continue
        models = on_contig.get(seqid, 0) + sum(
            on_contig.get(g, 0) for g, f in aliases.items() if f == seqid and g != f
        )
        rows.append(
            dict(
                assembly=name,
                seqid=seqid,
                kind=kind,
                evidence=evidence,
                action="organelle_genome"
                if item.get("organelle_only")
                else ("kept" if keep else "removed"),
                models=models,
            )
        )
    return rows


def _derive(task):
    """Write one sample's CDS and protein FASTAs and return its receipt entry."""
    name, genome, gff, aliases_path, provided, policy, folder, skip, keep = task
    try:
        return _derive_sample(
            name,
            genome,
            gff,
            aliases_path,
            provided,
            policy,
            Path(folder),
            set(skip),
            keep,
        )
    except TwigError as exc:
        raise TwigError(f"{name}: {exc}") from exc


def _derive_sample(
    name, genome, gff, aliases_path, provided, policy, folder, skip, keep=False
):  # noqa: E501
    from twig.seqlab.organelles import detect, filter_gff

    aliases = _seqid_map(Path(aliases_path)) if aliases_path else {}
    organelles = detect(Path(genome), Path(gff), aliases)
    on_organelle = defaultdict(int)
    staged = folder / f".{name}.gff3.gz"
    normal = _normalize(Path(gff), staged, aliases)
    source = staged if normal else Path(gff)
    models = _annotation(source)
    _extract(Path(genome), models)
    contigs = {model["features"][0]["contig"] for model in models.values()}
    # A sample made only of organelle contigs is an organelle genome, kept
    # whole; removal applies to nuclear assemblies that carry organelles.
    organelle_only = bool(contigs) and contigs <= organelles.keys()
    for model in models.values():
        contig = model["features"][0]["contig"]
        # Excluded contigs stay in the genome but contribute no proteins.
        if contig in skip:
            model["issues"].append("excluded_seqid")
        if contig in organelles:
            on_organelle[contig] += 1
            if not keep and not organelle_only:
                model["issues"].append("organelle_seqid")
    phases = {}
    cds_hashes = _provided(provided.get("cds"), _normal_cds)
    pep_hashes = _provided(provided.get("pep"), _normal_pep)
    cds_path = folder / f"{name}.cds.fa.gz"
    pep_path = folder / f"{name}.pep.fa.gz"
    table = folder / f"{name}.models.tsv"
    counts = dict.fromkeys(
        (
            "models",
            "written",
            "excluded",
            "excluded_seqid",
            "excluded_organelle",
            "initial_partial",
            "terminal_partial",
            "internal_stop",
            "no_terminal_stop",
            "unsupported_convention",
            "phase_inferred",
            "phase_unresolved",
            "phase_changed",
            "gff_phase_suspect",
            "provided_cds_identical",
            "provided_pep_identical",
        ),
        0,
    )
    with (
        gzip.open(cds_path, "wt", compresslevel=6) as cds_out,
        gzip.open(pep_path, "wt", compresslevel=6) as pep_out,
        table.open("w", newline="") as stream,
    ):
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(_MODELS)
        for mid in sorted(models):
            model = models[mid]
            counts["models"] += 1
            issues = sorted(set(model["issues"]))
            first = model["features"][0]
            row = [name, mid, model.get("native_gene") or "", first["contig"]]
            row.append(first["strand"])
            fatal = _EXCLUDE.intersection(issues) or not all(
                "sequence" in f for f in model["features"]
            )
            if fatal:
                counts["excluded"] += 1
                counts["excluded_seqid"] += "excluded_seqid" in issues
                counts["excluded_organelle"] += "organelle_seqid" in issues
                writer.writerow([*row, "", "", "excluded", ",".join(issues), "", ""])
                continue
            infer = policy == "infer"
            coding, initial, inferred, filled = _coding(model, infer=infer)
            phases.update(filled)
            translated = _translate(coding)
            protein = _strip_stop(translated)
            flags = [i for i in issues if not (inferred and i.endswith("_phase"))]
            stated = first["phase"]
            if infer and stated is not None and stated != initial:
                counts["phase_changed"] += 1
            elif not inferred and "*" in protein:
                # Detection only: a stated phase that leaves internal stops while
                # the sequence alone gives a clean frame points at a wrong phase
                # column. Counted so run_extract can warn; output is unchanged.
                frame, clean = _infer_frame(
                    "".join(f["sequence"] for f in model["features"])
                )
                if frame in clean and frame != initial:
                    flags.append("gff_phase_suspect")
                    counts["gff_phase_suspect"] += 1
            if inferred:
                flags.append(inferred)
                key = (
                    "phase_unresolved"
                    if inferred == "phase_unresolved"
                    else "phase_inferred"
                )
                counts[key] += 1
            if initial:
                flags.append(f"initial_phase_{initial}")
                counts["initial_partial"] += 1
            if len(coding) % 3:
                flags.append("terminal_partial_codon")
                counts["terminal_partial"] += 1
            if "*" in protein:
                flags.append("internal_stop")
                counts["internal_stop"] += 1
            if not translated.endswith("*"):
                flags.append("no_terminal_stop")
                counts["no_terminal_stop"] += 1
            if "unsupported_convention" in issues:
                counts["unsupported_convention"] += 1
            cds_status = _match(coding, cds_hashes, _normal_cds)
            pep_status = _match(protein, pep_hashes, _normal_pep)
            counts["provided_cds_identical"] += cds_status == "identical"
            counts["provided_pep_identical"] += pep_status == "identical"
            gene = f" gene={model['native_gene']}" if model.get("native_gene") else ""
            cds_out.write(f">{mid}{gene}\n{coding}\n")
            pep_out.write(f">{mid}{gene}\n{protein}\n")
            counts["written"] += 1
            writer.writerow(
                [
                    *row,
                    len(coding),
                    len(protein),
                    "written",
                    ",".join(flags),
                    cds_status,
                    pep_status,
                ]
            )
    gff_out = None
    if normal or phases:
        gff_out = folder / f"{name}.gff3.gz"
        if phases:
            _fill_phases(source, gff_out, phases)
            staged.unlink(missing_ok=True)
        else:
            staged.rename(gff_out)
    if organelles and not keep and not organelle_only:
        # Graft reads the GFF again; without organelle rows it cannot meet
        # their repeated or circular-genome IDs.
        filtered = folder / f".{name}.nuclear.gff3.gz"
        filter_gff(gff_out or Path(gff), filtered, organelles)
        gff_out = folder / f"{name}.gff3.gz"
        filtered.replace(gff_out)
    return (
        name,
        counts,
        normal or {},
        gff_out is not None,
        organelles,
        dict(on_organelle),
        organelle_only,
    )


def run_extract(args):
    """Derive CDS and protein FASTAs from genome and GFF paths in samples.tsv.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed ``samples``, ``output``, ``derive``, ``exclude_seqids`` and
        ``workers`` options.

    Returns
    -------
    pathlib.Path
        The completed sample manifest, also printed to stdout.

    Raises
    ------
    TwigError
        If the manifest or a referenced file is invalid, or the output exists.
    """
    set_log_level(getattr(args, "log_level", "INFO"))
    started = monotonic()
    samples = args.samples.resolve(strict=True)
    output = args.output.absolute()
    if output.exists() or output.is_symlink():
        raise TwigError(f"Output path {output} already exists. Choose a new directory.")
    if args.workers < 1:
        raise TwigError(f"--workers must be at least 1 (got {args.workers}).")
    fields, rows = _rows(samples)
    fields, rows, notes = normalize(fields, rows, samples)
    for note in notes:
        logger.warning(note)
    base = samples.parent
    tasks, supplied, plan = [], [], {}
    for row in rows:
        name = row["assembly"]
        if name in plan:
            raise TwigError(f"{samples}: repeated assembly {name}")
        paths = {
            key: (base / row[key]).resolve() for key in _PATH_COLUMNS if row.get(key)
        }
        for key, path in paths.items():
            if not path.is_file():
                raise TwigError(f"{name}: {key} file is unavailable at {path}")
        gff = paths.get("gff") or paths.get("annotation")
        missing = [k for k in ("cds", "pep") if k not in paths]
        derive = args.derive == "all" or bool(missing)
        if row.get("source_kind", "genome") == "transcriptome":
            derive = False
        if derive and not (gff and "genome" in paths):
            raise TwigError(
                f"{name}: missing {' and '.join(missing) or 'CDS/PEP'}; "
                "supply genome and gff columns to derive them"
            )
        policy = row.get("cds_phase") or "gff"
        if policy not in ("gff", "infer"):
            raise TwigError(f"{name}: cds_phase must be gff or infer (got {policy!r})")
        plan[name] = dict(derive=derive, paths=paths, gff=gff, row=row, policy=policy)
        if derive:
            provided = {k: str(paths[k]) for k in ("cds", "pep") if k in paths}
            tasks.append(
                (
                    name,
                    str(paths["genome"]),
                    str(gff),
                    str(paths["seqid_map"]) if "seqid_map" in paths else "",
                    provided,
                    policy,
                )
            )
        elif row.get("source_kind", "genome") != "transcriptome" and (
            gff or "genome" in paths
        ):
            supplied.append(
                (
                    name,
                    str(paths.get("genome", "")),
                    str(gff or ""),
                    str(paths.get("seqid_map", "")),
                    {k: str(paths[k]) for k in ("cds", "pep") if k in paths},
                )
            )
    work = output.with_name(output.name + ".partial")
    if work.exists():
        shutil.rmtree(work)
    folder = work / "derived"
    folder.mkdir(parents=True)
    logger.info(
        "Deriving CDS and proteins for {} of {} assemblies into {}",
        len(tasks),
        len(rows),
        output / "derived",
    )
    receipt = dict(
        format="twig-ingest-v2",
        twig_version=__version__,
        created=_now(),
        command=getattr(args, "_command", None),
        source_manifest=dict(path=str(samples), sha256=digest_file(samples)),
        derive=args.derive,
        assemblies={},
    )
    skip = sorted(getattr(args, "exclude_seqids", None) or [])
    receipt["exclude_seqids"] = skip
    if skip:
        logger.info("Excluding models on contigs named {}", ", ".join(skip))
    keep = bool(getattr(args, "keep_organelles", False))
    receipt["keep_organelles"] = keep
    jobs = [(*task, str(folder), skip, keep) for task in tasks]
    checks = [(*task, str(folder), keep) for task in supplied]
    if args.workers > 1:
        pool = ProcessPoolExecutor(
            max_workers=args.workers,
            mp_context=get_context("spawn"),
            # Spawned workers start with loguru's default format.
            initializer=set_log_level,
            initargs=("INFO",),
        )
        results = pool.map(_derive, jobs)
        filtered = pool.map(filter_supplied, checks)
    else:
        pool, results = None, map(_derive, jobs)
        filtered = map(filter_supplied, checks)
    contig_rows, record_rows = [], []
    try:
        for name, counts, normal, gff_written, organelles, on_contig, only in results:
            plan[name]["organelles"] = organelles
            plan[name]["organelle_only"] = only
            contig_rows.extend(
                _organelle_rows(name, organelles, on_contig, plan[name], keep)
            )
            logger.info(
                "{}: wrote {:,} of {:,} models to {} and {} ({:,} excluded, "
                "{:,} with internal stops)",
                name,
                counts["written"],
                counts["models"],
                output / "derived" / f"{name}.cds.fa.gz",
                output / "derived" / f"{name}.pep.fa.gz",
                counts["excluded"],
                counts["internal_stop"],
            )
            if not counts["written"]:
                raise TwigError(f"{name}: no CDS models could be reconstructed")
            suspect = counts["gff_phase_suspect"]
            if suspect >= max(_SUSPECT_MIN, _SUSPECT_FRACTION * counts["models"]):
                logger.warning(
                    "{}: {:,} of {:,} models ({:.0%}) have internal stops under the "
                    "GFF phases but translate cleanly with the frame inferred from "
                    "the sequence. The phase column is likely wrong in this GFF. "
                    "To use inferred frames, set cds_phase=infer for this sample in "
                    "samples.tsv and rerun. Affected models are flagged "
                    "gff_phase_suspect in {}.",
                    name,
                    suspect,
                    counts["models"],
                    suspect / counts["models"],
                    output / "derived" / f"{name}.models.tsv",
                )
            if plan[name]["policy"] == "infer":
                logger.warning(
                    "{}: using frames inferred from the sequence (cds_phase=infer); "
                    "{:,} models changed from their GFF phase and are flagged "
                    "phase_inferred_N.",
                    name,
                    counts["phase_changed"],
                )
            plan[name]["counts"] = counts
            plan[name]["normalized"] = normal
            plan[name]["gff_written"] = gff_written
            if gff_written:
                logger.info(
                    "{}: wrote a normalized GFF to {} (seqids renamed {:,}, "
                    "parentless CDS linked {:,}, inferred transcripts {:,}, "
                    "inferred phases {:,})",
                    name,
                    output / "derived" / f"{name}.gff3.gz",
                    normal.get("renamed", 0),
                    normal.get("linked_cds", 0),
                    normal.get("inferred_transcripts", 0),
                    counts["phase_inferred"] + counts["phase_unresolved"],
                )
        for name, organelles, outputs, report, on_contig, only in filtered:
            item = plan[name]
            item["organelles"] = organelles
            item["organelle_only"] = only
            item["filtered"] = {k: str(v) for k, v in outputs.items()}
            item["filter_report"] = {
                k: {"removed": v["removed"]} for k, v in report.items()
            }
            contig_rows.extend(_organelle_rows(name, organelles, on_contig, item, keep))
            if organelles and not item["gff"] and not keep:
                logger.warning(
                    "{}: the genome has organelle contigs but no GFF, so its "
                    "supplied CDS and proteins could not be filtered.",
                    name,
                )
            for kind, entry in report.items():
                for record, status in entry.get("records", ()):
                    record_rows.append(
                        dict(assembly=name, file=kind, record_id=record, status=status)
                    )
                if entry["removed"]:
                    logger.info(
                        "{}: removed {:,} organelle records from the supplied {}",
                        name,
                        entry["removed"],
                        kind.upper() if kind != "gff" else "GFF",
                    )
                unplaced = sum(
                    status == "unplaced" for _, status in entry.get("records", ())
                )
                if unplaced:
                    logger.warning(
                        "{}: {:,} supplied {} records match no GFF model, so "
                        "Twig cannot tell whether they are organelle genes. "
                        "They are kept and listed in {}.",
                        name,
                        unplaced,
                        kind.upper(),
                        output / "review" / "organelle-records.tsv",
                    )
    finally:
        if pool:
            pool.shutdown()
    organelle_genomes = sorted(n for n, i in plan.items() if i.get("organelle_only"))
    nuclear = sorted(n for n, i in plan.items() if not i.get("organelle_only"))
    receipt["organelle_genomes"] = organelle_genomes
    receipt["mixed_genomes"] = bool(organelle_genomes and nuclear)
    if organelle_genomes and nuclear:
        # Organelle genes in a nuclear run form large spurious families, so
        # mixing needs an explicit choice (for example to study transfers).
        if not keep:
            shutil.rmtree(work, ignore_errors=True)
            raise TwigError(
                "The sheet mixes organelle genomes ({}) with nuclear assemblies ({}). "
                "Run them separately, or add --keep-organelles to analyze them "
                "together, for example to study organelle-to-nucleus "
                "transfers.".format(
                    ", ".join(organelle_genomes[:3]), ", ".join(nuclear[:3])
                )
            )
        logger.warning(
            "Analyzing organelle genomes ({}) together with nuclear assemblies, as "
            "requested with --keep-organelles. This is not a standard run.",
            ", ".join(organelle_genomes),
        )
    (work / "review").mkdir()
    write_report(work / "review" / "organelles.tsv", contig_rows, record_rows)
    if contig_rows:
        logger.info(
            "{} organelle contigs {} in {} assemblies; see {}",
            len(contig_rows),
            "kept (--keep-organelles)" if keep else "removed",
            len({row["assembly"] for row in contig_rows}),
            output / "review" / "organelles.tsv",
        )
    out_fields = list(fields)
    columns = ["cds", "pep", "provided_cds", "provided_pep"]
    if any(
        item.get("gff_written") or "gff" in item.get("filtered", {})
        for item in plan.values()
    ):
        columns.append("gff")
    if any("corset_clusters" in item["paths"] for item in plan.values()):
        columns += ["assembler_parent_map", "provided_corset_clusters"]
    for column in columns:
        if column not in out_fields:
            out_fields.append(column)
    manifest = work / "samples.tsv"
    # Hash every input and every file written so far in one parallel pass; the
    # serial loop below then only looks digests up.
    digests = _digest_all(
        [p for item in plan.values() for p in item["paths"].values()]
        + [p for p in (work / "derived").glob("*") if p.is_file()],
        args.workers,
    )

    def digest(path):
        key = str(Path(path).resolve())
        if key not in digests:
            digests[key] = digest_file(path)
        return digests[key]

    staged = []
    for name, item in plan.items():
        row = dict(item["row"])
        # Point every original path at its absolute location so the new
        # manifest can live in the output directory.
        for key, path in item["paths"].items():
            row[key] = str(path)
        entry = dict(
            derived=item["derive"],
            phase_policy=item["policy"],
            inputs={
                k: dict(path=str(p), sha256=digest(p)) for k, p in item["paths"].items()
            },
        )
        if item["derive"]:
            row["provided_cds"] = row.get("cds", "") or ""
            row["provided_pep"] = row.get("pep", "") or ""
            files = {
                "cds": f"derived/{name}.cds.fa.gz",
                "pep": f"derived/{name}.pep.fa.gz",
                "models": f"derived/{name}.models.tsv",
            }
            if item["gff_written"]:
                gff_out = f"derived/{name}.gff3.gz"
                files["gff"] = gff_out
                row["gff"] = gff_out
                if row.get("annotation"):
                    row["annotation"] = gff_out
            row["cds"], row["pep"] = files["cds"], files["pep"]
            entry["outputs"] = {
                k: dict(path=v, sha256=digest(work / v)) for k, v in files.items()
            }
            entry["counts"] = item["counts"]
            entry["normalized_gff"] = item["normalized"]
        elif item.get("filtered"):
            files = {}
            for key, path in item["filtered"].items():
                rel = f"derived/{Path(path).name}"
                files[key] = rel
                if key in ("cds", "pep"):
                    row[f"provided_{key}"] = row.get(key, "") or ""
                    row[key] = rel
                else:
                    row["gff"] = rel
                    if row.get("annotation"):
                        row["annotation"] = rel
            entry["outputs"] = {
                k: dict(path=v, sha256=digest(work / v)) for k, v in files.items()
            }
            entry["organelle_filter"] = item["filter_report"]
        entry["organelles"] = {
            seqid: dict(kind=kind, evidence=evidence)
            for seqid, (kind, evidence) in item.get("organelles", {}).items()
        }
        # Check isoform parents on the files the sheet now names.
        final = {
            key: work / row[key] if not Path(row[key]).is_absolute() else Path(row[key])
            for key in _PATH_COLUMNS
            if row.get(key)
        }
        staged.append((name, row, entry, final))
    # Checking isoform parents reads every protein FASTA and GFF, so run the
    # assemblies side by side; each writes only its own file in derived/.
    logger.info("Checking isoform parents for {} assemblies", len(staged))
    parents_started = monotonic()
    jobs = [(name, row, final, folder) for name, row, _, final in staged]
    if args.workers > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(
            max_workers=min(args.workers, len(jobs)),
            mp_context=get_context("spawn"),
            initializer=set_log_level,
            initargs=("INFO",),
        ) as parent_pool:
            checked = list(parent_pool.map(check_parents, *zip(*jobs)))
    else:
        checked = [check_parents(*job) for job in jobs]
    logger.info("Checked isoform parents in {:.0f} s", monotonic() - parents_started)
    parent_rows = []
    with manifest.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, out_fields, delimiter="\t", lineterminator="\n", restval=""
        )
        writer.writeheader()
        for (name, row, entry, _), (report, parents) in zip(staged, checked):
            parent_rows.append(report)
            if parents is not None:
                rel = f"derived/{parents.name}"
                row["assembler_parent_map"] = rel
                row["provided_corset_clusters"] = row.pop("corset_clusters")
                entry.setdefault("outputs", {})["assembler_parent_map"] = dict(
                    path=rel, sha256=digest(parents)
                )
            if message := parent_warning(report):
                logger.warning(message)
            receipt["assemblies"][name] = entry
            writer.writerow(row)
    write_parent_report(work / "review" / "parent-maps.tsv", parent_rows)
    receipt["parent_maps"] = {row["assembly"]: row["status"] for row in parent_rows}
    checks = check_inputs(work, manifest, args.workers)
    # Later commands verify these hashes instead of re-checking every file.
    # Reuse digests computed above so large genomes are hashed once.
    receipt["files"] = sheet_files(manifest, _PATH_COLUMNS, digests)
    receipt["sheet"] = dict(path="samples.tsv", sha256=digest_file(manifest))
    receipt["checks"] = checks
    receipt["seconds"] = round(monotonic() - started, 1)
    (work / "ingest.json").write_text(json.dumps(receipt, indent=2) + "\n")
    work.rename(output)
    if not checks["passed"]:
        raise TwigError(
            "Unresolved protein-to-CDS links by assembly: {}. Review {} and fix the "
            "inputs, then rerun twig ingest. Later commands refuse this sheet.".format(
                checks["unresolved_links"], output / "review" / "id-link-review.tsv"
            )
        )
    logger.info(
        "Wrote the checked sample sheet {}. Pass it to twig search and twig graft.",
        output / "samples.tsv",
    )
    print(output / "samples.tsv")
    return output / "samples.tsv"
