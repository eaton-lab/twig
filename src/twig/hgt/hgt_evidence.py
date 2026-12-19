"""Trace candidate and comparison neighborhoods across independently annotated genomes."""

import csv
import hashlib
import json
import re
import shutil
import subprocess
from argparse import Namespace
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.hgt.cli import _DEFAULTS
from twig.hgt.neighborhood import _bracket, _genes, _links, _maps, _windows, _walk_pairs
from twig.hgt.progress import _run_items
from twig.locus.annotation import _unique_fasta
from twig.locus.miniprot import _parse_miniprot
from twig.seqlab.prepare import _read_samples
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.scratch import diamond_tmpdir
from twig.utils.legacy import DictReader

_INTERVAL = "neighborhood assembly anchor_status focal_evidence contig start1 end1 orientation left_gene right_gene bp ambiguous_bases longest_N_run gene_count annotated_focal_genes elsewhere_focal_genes window_sha256"
_HITS = "query protein identity query_cov subject_cov bitscore gene contig start1 end1 strand"
_GENES = "neighborhood assembly contig start1 end1 strand gene feature name overlaps_boundary"
_MODELS = "neighborhood assembly contig start1 end1 strand query_coverage identity frameshifts stops"


def _table(path, fields, rows):
    with path.open("w") as out:
        writer = csv.DictWriter(
            out, fieldnames=fields.split(), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def _run(command, wd, stdout=None):
    command = list(map(str, command))
    with (wd / "commands.jsonl").open("a") as log:
        log.write(json.dumps(command) + "\n")
    with (wd / "tools.log").open("ab") as log:
        if stdout:
            with stdout.open("wb") as out:
                result = subprocess.run(command, stdout=out, stderr=log)
        else:
            result = subprocess.run(command, stdout=log, stderr=log)
    if result.returncode:
        raise TwigError(
            f"{command[0]} failed ({result.returncode}); see {wd}/tools.log"
        )


def _specs(args, samples):
    with args.anchors.open() as f:
        reader = DictReader(f, delimiter="\t")
        if not {"neighborhood", "assembly", "left", "focal", "right"} <= set(
            reader.fieldnames or []
        ):
            raise TwigError(
                "Anchor TSV requires neighborhood, assembly, left, focal, right"
            )
        specs = list(reader)
        if any(
            None in row
            or not all(
                row[k] for k in ("neighborhood", "assembly", "left", "focal", "right")
            )
            for row in specs
        ):
            raise TwigError("Malformed or incomplete anchor row")
    labels = [r["neighborhood"] for r in specs]
    if (
        not specs
        or len(labels) != len(set(labels))
        or any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", s or "") for s in labels)
    ):
        raise TwigError("Supply unique nonempty filesystem-safe neighborhood labels")
    peptides, orientations, generated, trace = {}, {}, [], []
    for assembly in sorted({r["assembly"] for r in specs}):
        if assembly not in samples:
            raise TwigError(f"Anchor assembly {assembly!r} has no sample row")
        files, meta = samples[assembly]
        mapping = _maps(args.parent_maps, assembly)
        if (
            not mapping
            or not {"gff", "pep", "genome"} <= files.keys()
            or meta.get("source_kind") == "transcriptome"
        ):
            raise TwigError(
                f"{assembly}: anchor source needs a genomic annotation, genome, PEP and parent map"
            )
        subset = [r for r in specs if r["assembly"] == assembly]
        ids = {r[role] for r in subset for role in ("left", "focal", "right")}
        annotation = _genes(files["gff"])
        genes = _links(mapping, annotation, ids)
        sequences = {}
        for header, seq in _unique_fasta(files["pep"]):
            pid = header.split()[0]
            if (pid in ids or args.walk_genes) and seq.rstrip("*"):
                sequences[pid] = seq.rstrip("*").upper()
        if args.walk_genes:
            missing = [r["focal"] for r in subset if r["focal"] not in genes]
            if missing:
                raise TwigError(
                    f"{assembly}: missing focal gene for flank walk: {missing}"
                )
            extra, records = _walk_pairs(
                subset, annotation, mapping, genes, sequences, args.walk_genes
            )
            generated.extend(extra)
            trace.extend(records)
            subset.extend(extra)
            ids.update(r[role] for r in extra for role in ("left", "right"))
            genes = _links(mapping, annotation, ids)
        peptides.update({(assembly, p): sequences[p] for p in ids if p in sequences})
        for r in subset:
            triplet = [r[role] for role in ("left", "focal", "right")]
            if any(p not in genes or (assembly, p) not in peptides for p in triplet):
                raise TwigError(
                    f"{r['neighborhood']}: source protein or gene coordinate missing for {triplet}"
                )
            left, focal, right = (genes[p] for p in triplet)
            if not (
                left.contig == focal.contig == right.contig
                and left.end < focal.start <= focal.end < right.start
                and {left.strand, right.strand} <= {"+", "-"}
            ):
                raise TwigError(
                    f"{r['neighborhood']}: left/focal/right must bracket the source locus in ascending reference coordinates"
                )
            orientations[r["neighborhood"]] = (left, right)
    specs.extend(generated)
    if len({r["neighborhood"] for r in specs}) != len(specs):
        raise TwigError("Flank-walk labels collide with a supplied neighborhood name")
    return specs, peptides, orientations, trace


def _protein_search(args, wd, pep, query):
    raw = wd / "diamond.tsv"
    with TemporaryDirectory(dir=wd) as tmp:
        db = Path(tmp) / "proteins"
        _run(
            ["diamond", "makedb", "--in", pep, "--db", db, "--threads", args.threads],
            wd,
        )
        _run(
            [
                "diamond",
                "blastp",
                "-q",
                query,
                "-d",
                db,
                "--sensitive",
                "--max-target-seqs",
                "0",
                "--evalue",
                "1e-5",
                *diamond_tmpdir(),
                "--threads",
                args.threads,
                "-o",
                raw,
                "--outfmt",
                "6",
                "qseqid",
                "sseqid",
                "pident",
                "qcovhsp",
                "scovhsp",
                "bitscore",
            ],
            wd,
        )
    hits = defaultdict(list)
    with raw.open() as f:
        for line in f:
            query_id, pid, ident, qc, sc, score = line.split()
            if (
                float(ident) >= args.min_identity
                and min(float(qc), float(sc)) >= args.min_coverage
            ):
                hits[query_id].append(
                    dict(
                        query=query_id,
                        protein=pid,
                        identity=float(ident),
                        query_cov=float(qc),
                        subject_cov=float(sc),
                        bitscore=float(score),
                    )
                )
    return hits


def _near(hits, links, fraction):
    best = max((r["bitscore"] for r in hits), default=0)
    return {links.get(r["protein"]) for r in hits if r["bitscore"] >= fraction * best}


def _assess_dna(args, wd, row, seq, query_id, protein, annotated):
    name = row["neighborhood"]
    window = wd / (name + ".fa")
    window.write_text(">interval\n" + seq + "\n")
    row.update(
        bp=len(seq),
        ambiguous_bases=sum(c not in "ACGT" for c in seq),
        longest_N_run=max((len(s[0]) for s in re.finditer("N+", seq)), default=0),
        window_sha256=hashlib.sha256(seq.encode()).hexdigest(),
    )
    models = []
    if seq:
        query = wd / (name + ".query.fa")
        query.write_text(f">{query_id}\n{protein}\n")
        output = wd / (name + ".miniprot.gff")
        _run([args.miniprot, "--gff", "-t", args.threads, window, query], wd, output)
        for m in _parse_miniprot(output, {query_id: {"sequence": protein}}):
            loc = m["location"]
            models.append(
                dict(
                    neighborhood=name,
                    assembly=row["assembly"],
                    contig=row["contig"],
                    start1=row["start1"] + loc["start"],
                    end1=row["start1"] + loc["end"] - 1,
                    strand=loc["strand"],
                    query_coverage=m["query_coverage"],
                    identity=float(loc["attributes"]["Identity"]),
                    frameshifts=m["backend_frameshifts"],
                    stops=m["backend_internal_stops"],
                )
            )
    strong = [
        m
        for m in models
        if m["query_coverage"] * 100 >= args.min_coverage
        and m["identity"] * 100 >= args.min_identity
    ]
    # A high scoring hit somewhere in the window cannot independently confirm a different annotation.
    concordant = any(
        m["strand"] == g.strand and m["start1"] <= g.end and m["end1"] >= g.start
        for g in annotated
        for m in strong
    )
    if concordant:
        evidence = "annotated_and_genomic_hit"
    elif annotated:
        evidence = "annotated_hit_without_concordant_genomic_hit"
    elif strong:
        evidence = "genomic_hit_without_matching_annotation"
    elif models:
        evidence = "partial_or_weak_genomic_hit"
    elif row["ambiguous_bases"]:
        evidence = "no_hit_in_assembled_bases_incomplete_interval"
    else:
        evidence = "no_detectable_interval_hit"
    row["focal_evidence"] = evidence
    return models


def _target(args, wd, assembly, sample, specs, peptides, aliases, sources):
    files, meta = sample
    wd.mkdir()
    rows = {
        r["neighborhood"]: dict(
            neighborhood=r["neighborhood"],
            assembly=assembly,
            focal_evidence="unassessed",
        )
        for r in specs
    }
    mapping = _maps(args.parent_maps, assembly)
    inputs = {k: str(v) for k, v in files.items() if k in {"genome", "gff", "pep"}}
    if "genome" in files:
        inputs["genome_sha256"] = digest_file(files["genome"])
    inputs["parent_map"] = str(mapping) if mapping else None
    (wd / "inputs.json").write_text(json.dumps(inputs, indent=2) + "\n")
    if (
        meta.get("source_kind") == "transcriptome"
        or not mapping
        or not {"genome", "gff", "pep"} <= files.keys()
    ):
        for row in rows.values():
            row["anchor_status"] = "genomic_inputs_unavailable"
        return list(rows.values()), [], []
    hits = _protein_search(args, wd, files["pep"], wd.parent / "queries.fa")
    genes = _genes(files["gff"])
    links = _links(
        mapping, genes, {r["protein"] for group in hits.values() for r in group}
    )
    details = []
    for group in hits.values():
        for hit in group:
            g = links.get(hit["protein"])
            details.append(
                dict(
                    hit,
                    **(
                        dict(
                            gene=g.id,
                            contig=g.contig,
                            start1=g.start,
                            end1=g.end,
                            strand=g.strand,
                        )
                        if g
                        else {}
                    ),
                )
            )
    _table(wd / "protein-hits.tsv", _HITS, details)
    requested, between, supported = {}, [], {}
    for spec in specs:
        name = spec["neighborhood"]
        row = rows[name]
        left, focal, right = [
            hits[aliases[spec["assembly"], spec[k]]] for k in ("left", "focal", "right")
        ]
        status, pair = _bracket(
            _near(left, links, args.near_best),
            _near(right, links, args.near_best),
            sources[name],
            args.max_span,
        )
        row["anchor_status"] = status
        if not pair:
            continue
        a, b = sorted(pair, key=lambda x: x.start)
        start, end = a.end + 1, b.start - 1
        row.update(
            contig=a.contig,
            start1=start,
            end1=end,
            orientation="+" if a == pair[0] else "-",
            left_gene=pair[0].id,
            right_gene=pair[1].id,
        )
        inside = {
            g
            for g in genes[a.contig]
            if start <= end and g.end >= start and g.start <= end and g not in pair
        }
        row["gene_count"] = len(inside)
        for g in sorted(inside):
            between.append(
                dict(
                    neighborhood=name,
                    assembly=assembly,
                    contig=g.contig,
                    start1=g.start,
                    end1=g.end,
                    strand=g.strand,
                    gene=g.id,
                    feature=g.kind,
                    name=g.name,
                    overlaps_boundary=int(g.start < start or g.end > end),
                )
            )
        focal_genes = {links[h["protein"]] for h in focal if h["protein"] in links}
        supported[name] = focal_genes & inside
        row["annotated_focal_genes"] = ",".join(sorted(g.id for g in supported[name]))
        row["elsewhere_focal_genes"] = ",".join(
            sorted(g.contig + "|" + g.id for g in focal_genes - inside)
        )
        requested[name] = a.contig, start, end
    models = []
    windows = _windows(files["genome"], requested)
    for spec in specs:
        name = spec["neighborhood"]
        if name in windows:
            key = spec["assembly"], spec["focal"]
            models.extend(
                _assess_dna(
                    args,
                    wd,
                    rows[name],
                    windows[name],
                    aliases[key],
                    peptides[key],
                    supported[name],
                )
            )
    return list(rows.values()), between, models


def run_hgt_evidence(args: Namespace) -> None:
    """Collect and archive genomic evidence for candidate neighborhoods.

    Args
    ----
    args : Namespace
        Sample manifest, parent maps, thresholds and output path. Supply an anchor
        manifest for a neighborhood search or a completed receipt directory, named
        neighborhood and affinity assembly for a DNA and neighbor-tree comparison.
        Use export_report with a finished block directory to write an offline ZIP.

    Returns
    -------
    None
        Writes the selected analysis and its checksum receipt to a new directory.
        Block comparison also writes a browser report, DNA boundary tables,
        homolog alignments and neighbor-tree decisions. Export writes a ZIP instead.

    Raises
    ------
    TwigError
        For invalid source anchors, unavailable tools, reused outputs or failed searches.
    """
    fresh = getattr(args, "validate_iqtree", None)
    if (fresh or getattr(args, "iqtree_results", None)) and getattr(
        args, "anchors", None
    ):
        raise TwigError(
            "IQ-TREE validation requires --compare-block or --export-report"
        )
    if (
        getattr(args, "iqtree", None) is not None
        or getattr(args, "iqtree_threads", None) is not None
    ) and not fresh:
        raise TwigError("--iqtree and --iqtree-threads require --validate-iqtree")
    if (
        fresh
        and getattr(args, "iqtree_threads", None) is not None
        and args.iqtree_threads < 1
    ):
        raise TwigError("--iqtree-threads must be positive")
    if getattr(args, "export_report", None):
        from twig.hgt.supplement import _export_report

        if set(vars(args)).intersection(_DEFAULTS) or any(
            getattr(args, k, None) is not None
            for k in ("samples", "parent_maps", "neighborhood", "affinity_assembly")
        ):
            raise TwigError(
                "--export-report uses saved settings. Omit analysis inputs and search options."
            )
        return _export_report(args.export_report, args.output, args)
    for key, default in _DEFAULTS.items():
        vars(args).setdefault(key, default)
    if not args.samples or not args.parent_maps:
        raise TwigError(
            "--anchors and --compare-block both require --samples and --parent-maps"
        )
    if (
        args.walk_genes < 0
        or min(args.workers, args.threads, args.max_span) < 1
        or not 0 < args.near_best <= 1
        or not all(0 < x <= 100 for x in (args.min_coverage, args.min_identity))
    ):
        raise TwigError("Invalid worker count, span, or similarity threshold")
    if getattr(args, "compare_block", None):
        from twig.hgt.block_compare import _compare_block

        return _compare_block(args)
    if getattr(args, "neighborhood", None) or getattr(args, "affinity_assembly", None):
        raise TwigError(
            "--neighborhood and --affinity-assembly require --compare-block"
        )
    for tool in ("diamond", args.miniprot):
        if not shutil.which(tool):
            raise TwigError(f"Executable unavailable: {tool}")
    samples = _read_samples(args.samples)
    specs, peptides, sources, trace = _specs(args, samples)
    root = args.output.resolve()
    if root.exists():
        raise TwigError(f"Choose a new output directory: {root}")
    root.mkdir(parents=True)
    _table(
        root / "tested-anchors.tsv",
        "neighborhood assembly left focal right",
        [
            {k: r[k] for k in ("neighborhood", "assembly", "left", "focal", "right")}
            for r in specs
        ],
    )
    if args.walk_genes:
        _table(
            root / "flank-walk.tsv",
            "neighborhood assembly offset gene protein status",
            trace,
        )
    aliases = {key: f"q{i}" for i, key in enumerate(sorted(peptides), 1)}
    (root / "queries.fa").write_text(
        "".join(f">{alias}\n{peptides[key]}\n" for key, alias in aliases.items())
    )
    _table(
        root / "queries.tsv",
        "query assembly protein",
        [dict(query=v, assembly=k[0], protein=k[1]) for k, v in aliases.items()],
    )
    for dest, path in (
        ("sample-manifest.tsv", args.samples),
        ("anchor-manifest.tsv", args.anchors),
    ):
        shutil.copyfile(path, root / dest)

    def run(assembly):
        return _target(
            args,
            root / assembly,
            assembly,
            samples[assembly],
            specs,
            peptides,
            aliases,
            sources,
        )

    results = _run_items(
        root,
        "trace neighborhoods",
        args.workers,
        {t: t for t in samples},
        run,
        brackets=len(specs),
    )
    for i, (file, fields) in enumerate(
        (
            ("intervals.tsv", _INTERVAL),
            ("genes.tsv", _GENES),
            ("genomic-hits.tsv", _MODELS),
        )
    ):
        _table(root / file, fields, [row for target in results for row in target[i]])
    versions = {
        cmd[0]: subprocess.check_output(cmd, text=True).strip()
        for cmd in (["diamond", "version"], [args.miniprot, "--version"])
    }
    receipt = dict(
        schema=1,
        versions=versions,
        settings={
            k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()
        },
        coordinates="1-based inclusive; interval excludes both anchor genes",
        checksums={
            str(p.relative_to(root)): digest_file(p)
            for p in sorted(root.rglob("*"))
            if p.is_file()
        },
    )
    (root / "run.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(root / "intervals.tsv")
