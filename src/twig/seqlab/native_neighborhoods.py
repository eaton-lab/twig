"""Study-independent native genomic neighborhoods for frozen Twig memberships."""

import csv
import gzip
import json
import sys
from collections import defaultdict
from itertools import combinations

from twig.seqlab.family_context import _index, _markers, _match, _checked
from twig.seqlab.phases import _taxon_map
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _pairs(taxa, anchors):
    """Find reciprocal unique brackets and crossed pairs of two such tracks."""
    # Compare only genes sharing a possible marker, never across identical taxa.
    by_marker = defaultdict(list)
    scores = defaultdict(dict)
    for i, flanks in enumerate(anchors):
        possible = {j for marker in flanks for j in by_marker[marker]}
        for j in possible:
            if taxa[i] != taxa[j] and (s := _match(flanks, anchors[j])):
                scores[i, taxa[j]][j] = scores[j, taxa[i]][i] = s
        for marker in flanks:
            by_marker[marker].append(i)
    best = {}
    for key, targets in scores.items():
        high = max(targets.values())
        if list(targets.values()).count(high) == 1:
            best[key] = max(targets, key=targets.get)
    tracks = defaultdict(list)
    for (i, sample), j in best.items():
        if taxa[i] < sample and best.get((j, taxa[i])) == i:
            tracks[taxa[i], sample].append((i, j))
    positives = set()
    negatives = set()
    for pair, matches in tracks.items():
        for i, j in matches:
            positives.add(tuple(sorted((i, j))))
        for (i, j), (k, h) in combinations(matches, 2):
            # An alternative supported by any bilateral bracket is ambiguous.
            if h not in scores[i, pair[1]] and j not in scores[k, pair[1]]:
                negatives.update([tuple(sorted((i, h))), tuple(sorted((k, j)))])
    if positives & negatives:
        raise TwigError("Conflicting evaluation pairs")
    return positives, negatives


def _available(meta):
    """Do not interpret transcript-coordinate GFFs as genomic gene order."""
    return {
        sample
        for sample, files in meta["samples"].items()
        if files.get("gff")
        and sample in meta["effective_parent_maps"]
        and meta.get("source_kind", {}).get(sample) != "transcriptome"
        and (files.get("genome") or meta.get("source_kind", {}).get(sample) == "genome")
    }


def _links(out, meta):
    """Use locus ordinals so changing a representative cannot change the brackets."""
    biological = _taxon_map(meta.get("assemblies", {}))
    families = defaultdict(list)
    with gzip.open(out / "loci.tsv.gz", "rt") as f:
        for row_id, row in enumerate(csv.DictReader(f, delimiter="\t"), 1):
            sample = row["taxon"]
            # One locus votes once per family even with multiple protein isoforms.
            for family in row["family"].split(","):
                families[family].append(
                    (row_id, biological.get(sample, sample), row["neighbors"])
                )
    counts = {}
    with gzip.open(out / "conserved-pairs.tsv.gz", "xt") as positive, gzip.open(
        out / "candidate-paralogs.tsv.gz", "xt"
    ) as crossed:
        for name, stream in (("conserved", positive), ("crossed", crossed)):
            counts[name] = 0
            print("family", "left_locus", "right_locus", sep="\t", file=stream)
        for family, rows in families.items():
            if len(rows) < 2:
                continue
            anchors = []
            for _, _, blob in rows:
                flanks = {int(k): v for k, v in json.loads(blob).items()}
                anchors.append(
                    {**_markers(flanks, family), **_markers(flanks, family, True)}
                )
            good, bad = _pairs([r[1] for r in rows], anchors)
            for name, stream, edges in (
                ("conserved", positive, good),
                ("crossed", crossed, bad),
            ):
                counts[name] += len(edges)
                for i, j in sorted(edges):
                    print(family, rows[i][0], rows[j][0], sep="\t", file=stream)
    return counts


def _build_native(root, members, meta, out):
    available = _available(meta)

    def progress(sample, counts, **kwargs):
        print(
            f"[prepare] {sample} linked {counts.get('linked',0):,}/{counts['assigned']:,} assigned proteins to genomic positions.",
            file=sys.stderr,
            flush=True,
        )

    out.mkdir()
    _index(
        root, members, set(), out, available=available, receipt=meta, report=progress
    )
    counts = _links(out, meta)
    coverage = {r["sample"]: r for r in json.loads((out / "index.json").read_text())}
    with (out / "annotation-coverage.tsv").open("w") as f:
        print(
            "sample",
            "status",
            "assigned",
            "linked",
            "parents",
            "bracketable",
            sep="\t",
            file=f,
        )
        for sample in meta["samples"]:
            c = coverage.get(sample, {})
            state = (
                "unassessed"
                if sample not in available
                else "linked"
                if c.get("linked")
                else "no_links"
            )
            print(
                sample,
                state,
                *[
                    c.get(k, 0) if sample in available else ""
                    for k in ("assigned", "linked", "parents", "bracketable")
                ],
                sep="\t",
                file=f,
            )
    _checked(members, meta["orthogroups"]["orthogroups_sha256"])
    return dict(
        format="twig-neighborhoods-v1",
        window=10,
        samples=sorted(available),
        **counts,
        hashes={path.name: digest_file(path) for path in sorted(out.iterdir())},
    )


def _prepare_native(root, members, meta):
    if not _available(meta):
        return
    receipt = _build_native(root, members, meta, root / "neighborhoods")
    meta["neighborhoods"] = receipt
    print(
        f"[prepare] Indexed {len(receipt['samples'])} genomes, {receipt['conserved']:,} conserved pairs and {receipt['crossed']:,} crossed pairs.",
        file=sys.stderr,
        flush=True,
    )


def _verified_native(root, members, meta, out):
    """Legacy preparations are read-only. Never silently rebuild a damaged index."""
    if not _available(meta):
        raise TwigError("No native genomic GFF-linked maps in --prepared")
    if "neighborhoods" not in meta:
        folder = out / "neighborhoods"
        _build_native(root, members, meta, folder)
        return folder
    folder = root / "neighborhoods"
    receipt = meta["neighborhoods"]
    required = {
        "loci.tsv.gz",
        "conserved-pairs.tsv.gz",
        "candidate-paralogs.tsv.gz",
        "annotation-coverage.tsv",
        "index.json",
    }
    if (
        receipt.get("format") != "twig-neighborhoods-v1"
        or set(receipt.get("hashes", {})) != required
        or receipt["samples"] != sorted(_available(meta))
    ):
        raise TwigError("Invalid neighborhood index in prepare.json")
    for name, pin in receipt["hashes"].items():
        _checked(folder / name, pin)
    return folder
