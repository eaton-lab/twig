"""Experimental, parent-preserving guides from native gene-order evidence."""

import gzip
import json
from collections import defaultdict
from pathlib import Path

from loguru import logger

from twig.locus.annotation import _unique_fasta
from twig.seqlab.alignment_identity import _sample_assembly
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader


def _cores(samples, links, conflicts):
    """Build disjoint stars, prioritizing centers with triangulated support."""
    neighbors = defaultdict(set)
    veto = defaultdict(set)
    for i, j in links:
        neighbors[i].add(j)
        neighbors[j].add(i)
    for i, j in conflicts:
        veto[i].add(j)
        veto[j].add(i)

    # A chain of local hits can bridge a duplication. Every member must
    # be linked directly to the center and no crossed pair may be locked.
    groups = []
    used = set()
    for i in sorted(neighbors, key=lambda k: (-len(neighbors[k]), k)):
        if i in used:
            continue
        core = {i}
        seen = {samples[i]}
        for j in sorted(
            neighbors[i] - used, key=lambda k: (-len(neighbors[i] & neighbors[k]), k)
        ):
            if samples[j] not in seen and not core & veto[j]:
                core.add(j)
                seen.add(samples[j])
        if len(core) >= 3:
            groups.append((i, sorted(core)))
            used.update(core)
    return groups


def _native_guides(prepared, panel, policy, expected):
    """Resolve prepared locus ordinals only for the requested parent families."""
    prepared = Path(prepared).resolve()
    root = prepared / "neighborhoods"
    path = prepared / "prepare.json"
    pin = dict(directory=str(root), sha256=digest_file(path), method="native-v1")
    if expected is not None and pin != expected:
        raise TwigError("Prepared neighborhood evidence changed since initialization")
    receipt = json.loads(path.read_text()).get("neighborhoods", {})
    if receipt.get("format") != "twig-neighborhoods-v1":
        raise TwigError(
            "--neighborhood-anchors needs a prepared native genomic neighborhood index"
        )

    def rows(filename):
        source = root / filename
        if digest_file(source) != receipt["hashes"].get(filename):
            raise TwigError(f"Neighborhood checksum mismatch for {source}")
        with gzip.open(source, "rt", newline="") as stream:
            yield from DictReader(stream, delimiter="\t")

    edges = defaultdict(list)
    vetoes = defaultdict(list)
    needed = defaultdict(set)
    for row in rows("conserved-pairs.tsv.gz"):
        group = row["family"]
        if group in panel:
            pair = int(row["left_locus"]), int(row["right_locus"])
            edges[group].append(pair)
            for locus in pair:
                needed[locus].add(group)
    for row in rows("candidate-paralogs.tsv.gz"):
        group = row["family"]
        if group in edges:
            vetoes[group].append((int(row["left_locus"]), int(row["right_locus"])))

    samples = {}
    copies = {}
    for ordinal, row in enumerate(rows("loci.tsv.gz"), 1):
        if ordinal not in needed:
            continue
        names = row["proteins"].split(",")
        if not needed[ordinal] <= set(row["family"].split(",")) or any(
            name.partition("__")[0] != row["assembly"] for name in names
        ):
            raise TwigError(f"Invalid family or sample for native locus {ordinal}")
        samples[ordinal] = _sample_assembly(names[0], policy)
        copies[ordinal] = names
    if needed.keys() != copies.keys():
        raise TwigError("Missing native locus for neighborhood comparison")

    guides = {}
    for group, pairs in edges.items():
        cores = _cores(samples, pairs, vetoes[group])
        if len(cores) < 2:
            continue
        # One gene can supply isoforms to multiple MCL families. Use only
        # the intersection with this parent's verified CDS inventory.
        children = {name.split()[0]: "" for name, _ in _unique_fasta(panel[group][0])}
        eligible = []
        for center, loci in cores:
            label = f"locus-{center}"
            eligible.append(label)
            for locus in loci:
                hits = children.keys() & copies[locus]
                if not hits or any(children[n] for n in hits):
                    raise TwigError(
                        f"{group}: missing or repeated anchored locus {locus}"
                    )
                for name in hits:
                    children[name] = label
        guides[group] = dict(
            method="native-v1",
            eligible=eligible,
            child=children,
            inflation=None,
            hgt_at_risk=None,
            assembly_map=policy.get("assembly_map", {}),
        )
    logger.info(
        "Native neighborhood guides for {}/{} families. Other families use the standard backbone.",
        len(guides),
        len(panel),
    )
    return pin, guides
