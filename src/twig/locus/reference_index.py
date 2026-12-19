"""Build shared, immutable searches and gene-level links between reference assemblies."""

import csv
import gzip
import json
import subprocess
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from loguru import logger

from twig.locus.reference_graph import _bracket_score, _Flanks, _Links, _relationships
from twig.locus.reference_projection import _catalog
from twig.seqlab.family_context import _layout
from twig.seqlab.family_workflow import _locked_path
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.slurm_plan import _lock
from twig.utils.scratch import diamond_tmpdir
from twig.utils.legacy import DictReader


def _targets(prep):
    if targets := prep.get("reference_targets"):
        return targets
    if ref := prep.get("external_reference"):
        return {ref["assembly"]: dict(ref, role="anchor", study=False)}
    raise TwigError(
        "Register reference genomes with twig graft -e or reference_role in the study manifest"
    )


def _offsets(models, exons, gff):
    """Index each gene once regardless of how many protein isoforms it has."""
    by_contig = defaultdict(dict)
    contigs = {}
    for pid, row in models.items():
        if row["status"] != "verified":
            continue
        gene, chrom = row["gene"], row["contig"]
        if contigs.setdefault(gene, chrom) != chrom:
            raise TwigError(f"Ambiguous reference gene {gene} on multiple contigs")
        start = exons[pid][0][0]
        by_contig[chrom][gene] = min(start, by_contig[chrom].get(gene, start))
    # Preserve gaps in the annotation, including genes whose proteins could
    # not be verified. Otherwise distant genes can look immediately adjacent.
    layout, _ = _layout(gff)
    result = {}
    for chrom, genes in by_contig.items():
        positions = [(start, g) for start, end, g in layout.get(chrom, ())]
        known = {g for start, g in positions}
        positions.extend((start + 1, g) for g, start in genes.items() if g not in known)
        for i, (_, gene) in enumerate(sorted(positions)):
            if gene in genes:
                if gene in result:
                    raise TwigError(f"Repeated reference gene {gene} in {chrom}")
                result[gene] = [chrom, i]
    return result


def _near_genes(path, query, target):
    """Collapse reference isoforms before testing competition between genes."""
    scores = defaultdict(dict)
    with path.open() as stream:
        for q, s, ident, qa, qb, ql, sa, sb, sl, bits in csv.reader(
            stream, delimiter="\t"
        ):
            if (
                float(ident) < 40
                or (int(qb) - int(qa) + 1) / int(ql) < 0.5
                or (int(sb) - int(sa) + 1) / int(sl) < 0.5
                or not query.get(q)
            ):
                continue
            # An unresolved competitor must still block an apparently unique hit.
            genes = scores[query[q]]
            gene = target.get(s) or None
            genes[gene] = max(genes.get(gene, 0), float(bits))
    found = {}
    for gene, hits in scores.items():
        high = max(hits.values())
        found[gene] = {g for g, v in hits.items() if v >= 0.95 * high}
    return found


def _brackets(links, left, right):
    """Score reciprocal flanks within ten genes, including inverted intervals."""
    flanks = _Flanks(left, right, links)
    for gene, other in links.items():
        yield gene, other, _bracket_score(flanks._neighbors(gene), right[other])


def _build(out, targets, args):
    genes, orders, proteins = {}, {}, {}
    with (out / "build.log").open("w") as log:

        def invoke(*command):
            print(*command, file=log, flush=True)
            subprocess.run(list(map(str, command)), stdout=log, stderr=log, check=True)

        for name, ref in targets.items():
            logger.info("Indexing {} reference {}", ref["role"], name)
            files = {
                k: _locked_path(Path(pin["path"]), pin["sha256"])
                for k, pin in ref["files"].items()
            }
            directory = out / name
            directory.mkdir()
            models, bins, exons = _catalog(files)
            del bins
            orders[name] = _offsets(models, exons, files["gff"])
            genes[name] = {
                p: r["gene"] for p, r in models.items() if r["status"] == "verified"
            }
            with gzip.open(directory / "models.json.gz", "wt") as stream:
                json.dump([models, exons, orders[name]], stream)
            proteins[name] = files["pep"]
            invoke(
                args.diamond,
                "makedb",
                "--in",
                files["pep"],
                "-d",
                directory / "reference",
                "--threads",
                args.threads,
            )
            invoke(
                args.minimap2,
                "-x",
                "splice",
                "-t",
                args.threads,
                "-d",
                directory / "reference.mmi",
                files["genome"],
            )

        def search(a, b):
            hits = out / "comparison.tsv"
            invoke(
                args.diamond,
                "blastp",
                "-q",
                proteins[a],
                "-d",
                out / b / "reference",
                "-o",
                hits,
                "--sensitive",
                "--evalue",
                "1e-8",
                "--max-target-seqs",
                "100",
                "--max-hsps",
                "1",
                *diamond_tmpdir(),
                "--threads",
                args.threads,
                "--outfmt",
                "6",
                *"qseqid sseqid pident qstart qend qlen sstart send slen bitscore".split(),
            )
            best = _near_genes(hits, genes[a], genes[b])
            hits.unlink()
            return best

        with (out / "correspondence.tsv").open("w") as stream, (
            out / "relationships.tsv"
        ).open("w") as audit:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            relationships = csv.writer(audit, delimiter="\t", lineterminator="\n")
            columns = [
                "reference",
                "gene",
                "other_reference",
                "other_gene",
                "bracketing_markers",
            ]
            writer.writerow(columns)
            relationships.writerow(
                [*columns, "status", "relationship", "layout", "other_layout"]
            )
            for a, b in combinations(sorted(targets), 2):
                logger.info("Comparing reference genes and flanks in {} and {}", a, b)
                forward, reverse = search(a, b), search(b, a)
                for g, h, score, status, shape, left, right in _relationships(
                    forward, reverse, orders[a], orders[b]
                ):
                    relationships.writerow(
                        [a, g, b, h, score, status, shape, left, right]
                    )
                    if status in {"reciprocal", "synteny_resolved"}:
                        writer.writerow([a, g, b, h, score])


def _index(root, targets, args, pin):
    """Only one array task builds the indexes. Never publish a partial set."""
    index = root / "index"
    with _lock(root / ".index.lock"):
        if not index.exists():
            with TemporaryDirectory(dir=root) as temp:
                path = Path(temp) / "index"
                path.mkdir()
                _build(path, targets, args)
                files = {
                    str(p.relative_to(path)): digest_file(p)
                    for p in path.rglob("*")
                    if p.is_file()
                }
                _atomic_json(path / "index.json", dict(plan=pin, files=files))
                path.rename(index)
    metadata = json.loads((index / "index.json").read_text())
    if metadata["plan"] != pin:
        raise TwigError("Reference indexes belong to a different mapping plan")
    for f, digest in metadata["files"].items():
        _locked_path(index / f, digest)
    links = _Links()
    with (index / "relationships.tsv").open() as stream:
        for r in DictReader(stream, delimiter="\t"):
            if r["status"] not in {"competing", "empty_interval"}:
                continue
            a, g = r["reference"], r["gene"]
            b, h = r["other_reference"], r["other_gene"]
            if r["status"] == "empty_interval":
                links.gaps.add((a, g, b) if g else (b, h, a))
            else:
                links.alternatives[a, g, b].add(h)
                links.alternatives[b, h, a].add(g)
    with (index / "correspondence.tsv").open() as stream:
        rows = csv.reader(stream, delimiter="\t")
        next(rows)
        for a, g, b, h, n in rows:
            links[a, g, b] = (h, int(n))
            links[b, h, a] = (g, int(n))
    return index, links


def _models(directory):
    with gzip.open(directory / "models.json.gz", "rt") as stream:
        models, exons, orders = json.load(stream)
    bins = defaultdict(set)
    for pid, features in exons.items():
        row = models[pid]
        for a, b in features:
            for k in range(a // 8192, (b - 1) // 8192 + 1):
                bins[row["contig"], k].add((row["gene"], a, b, row["strand"]))
    return models, bins, exons, orders
