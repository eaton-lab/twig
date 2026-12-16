"""Derive CDS and protein FASTAs from a genome and its GFF for each sample."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import shutil
from concurrent.futures import ProcessPoolExecutor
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
from twig.utils import TwigError, set_log_level
from twig.utils.provenance_schema import _now, digest_file

# Structural problems that make a reconstructed CDS meaningless. Models with
# only phase or convention flags are still written and reported.
_EXCLUDE = {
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
    "seqid_map",
)
_MODELS = (
    "sample",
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


def _rows(path):
    """Read the manifest without validating columns that later steps own."""
    with _open(path) as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = list(reader.fieldnames or [])
        if "taxon" not in fields or len(set(fields)) != len(fields):
            raise TwigError(f"{path}: expected unique TSV columns including taxon")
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


def _write_gff(source, dest, aliases):
    """Rename seqids in column 1 and sequence-region pragmas; keep all other bytes."""
    renamed = 0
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
            elif line.strip() and not line.startswith("#"):
                seqid, sep, rest = line.partition("\t")
                if seqid in aliases:
                    line = aliases[seqid] + sep + rest
                    renamed += 1
            out.write(line)
    return renamed


def _coding(model):
    """Return phase-trimmed CDS in transcript order with any separate GTF stop."""
    features = model["features"]
    raw = "".join(f["sequence"] for f in features)
    initial = features[0]["phase"] or 0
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
    return coding, initial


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


def _derive(task):
    """Write one sample's CDS and protein FASTAs and return its receipt entry."""
    name, genome, gff, aliases_path, provided, folder = task
    folder = Path(folder)
    aliases = _seqid_map(Path(aliases_path)) if aliases_path else {}
    models = _annotation(Path(gff))
    if aliases:
        for model in models.values():
            for feature in model["features"] + model["stop_features"]:
                feature["contig"] = aliases.get(feature["contig"], feature["contig"])
    _extract(Path(genome), models)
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
            "initial_partial",
            "terminal_partial",
            "internal_stop",
            "no_terminal_stop",
            "unsupported_convention",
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
                writer.writerow([*row, "", "", "excluded", ",".join(issues), "", ""])
                continue
            coding, initial = _coding(model)
            translated = _translate(coding)
            protein = _strip_stop(translated)
            flags = list(issues)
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
    return name, counts


def run_extract(args):
    """Derive CDS and protein FASTAs from genome and GFF paths in samples.tsv.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed ``samples``, ``output``, ``derive`` and ``workers`` options.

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
    base = samples.parent
    tasks, plan = [], {}
    for row in rows:
        name = row.get("sample") or row["taxon"]
        if name in plan:
            raise TwigError(f"{samples}: repeated sample {name}")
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
        if derive and row.get("genetic_code", "1") != "1":
            raise TwigError(f"{name}: extraction supports genetic code 1 only")
        plan[name] = dict(derive=derive, paths=paths, gff=gff, row=row)
        if derive:
            provided = {k: str(paths[k]) for k in ("cds", "pep") if k in paths}
            tasks.append(
                (
                    name,
                    str(paths["genome"]),
                    str(gff),
                    str(paths["seqid_map"]) if "seqid_map" in paths else "",
                    provided,
                )
            )
    if not tasks:
        raise TwigError(
            "Every row already has CDS and PEP paths. Use --derive all to rebuild them."
        )
    work = output.with_name(output.name + ".partial")
    if work.exists():
        shutil.rmtree(work)
    folder = work / "derived"
    folder.mkdir(parents=True)
    logger.info(
        "Deriving CDS and proteins for {} of {} samples into {}",
        len(tasks),
        len(rows),
        output / "derived",
    )
    receipt = dict(
        format="twig-extract-v1",
        twig_version=__version__,
        created=_now(),
        command=getattr(args, "_command", None),
        source_manifest=dict(path=str(samples), sha256=digest_file(samples)),
        derive=args.derive,
        samples={},
    )
    jobs = [(*task, str(folder)) for task in tasks]
    if args.workers > 1:
        pool = ProcessPoolExecutor(
            max_workers=args.workers, mp_context=get_context("spawn")
        )
        results = pool.map(_derive, jobs)
    else:
        pool, results = None, map(_derive, jobs)
    try:
        for name, counts in results:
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
            plan[name]["counts"] = counts
    finally:
        if pool:
            pool.shutdown()
    out_fields = list(fields)
    columns = ["cds", "pep", "provided_cds", "provided_pep"]
    if any("seqid_map" in item["paths"] for item in plan.values()):
        columns.append("gff")
    for column in columns:
        if column not in out_fields:
            out_fields.append(column)
    manifest = work / "samples.tsv"
    with manifest.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, out_fields, delimiter="\t", lineterminator="\n", restval=""
        )
        writer.writeheader()
        for name, item in plan.items():
            row = dict(item["row"])
            # Point every original path at its absolute location so the new
            # manifest can live in the output directory.
            for key, path in item["paths"].items():
                row[key] = str(path)
            entry = dict(
                derived=item["derive"],
                inputs={
                    k: dict(path=str(p), sha256=digest_file(p))
                    for k, p in item["paths"].items()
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
                if "seqid_map" in item["paths"]:
                    gff_out = f"derived/{name}.gff3.gz"
                    renamed = _write_gff(
                        item["gff"],
                        work / gff_out,
                        _seqid_map(item["paths"]["seqid_map"]),
                    )
                    logger.info(
                        "{}: renamed {:,} GFF seqids into {}",
                        name,
                        renamed,
                        output / gff_out,
                    )
                    files["gff"] = gff_out
                    row["gff"] = gff_out
                    if row.get("annotation"):
                        row["annotation"] = gff_out
                row["cds"], row["pep"] = files["cds"], files["pep"]
                entry["outputs"] = {
                    k: dict(path=v, sha256=digest_file(work / v))
                    for k, v in files.items()
                }
                entry["counts"] = item["counts"]
            receipt["samples"][name] = entry
            writer.writerow(row)
    receipt["seconds"] = round(monotonic() - started, 1)
    (work / "extract.json").write_text(json.dumps(receipt, indent=2) + "\n")
    work.rename(output)
    logger.info(
        "Wrote the completed manifest {}. Pass it to twig diamond-pw and twig prepare.",
        output / "samples.tsv",
    )
    print(output / "samples.tsv")
    return output / "samples.tsv"
