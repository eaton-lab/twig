"""Allelic pairs between the haplotypes of one sample, for calibrating families.

The two haplotypes of one organism carry an allele of nearly every gene at
matching positions. A pair of proteins that are reciprocal best hits between
two haplotypes, and whose genes sit between the same neighboring families on
both sides, is taken as an allelic pair. Pairs are called from the search and
the native neighborhood index, never from family labels of the pair itself, so
they also find alleles that the baseline clustering placed in different
families.
"""

import gzip
import json
from collections import Counter, defaultdict
from itertools import combinations

import numpy as np
from loguru import logger

from twig.seqlab.calibration_evidence import _best
from twig.seqlab.diamond_pw import _hit_index
from twig.seqlab.family_context import _match
from twig.seqlab.family_graph import _read_block
from twig.utils.legacy import DictReader

FIELDS = (
    "sample",
    "assembly_a",
    "assembly_b",
    "protein_a",
    "protein_b",
    "bitscore",
    "matched_flanks",
    "baseline_together",
)


def _phased(source) -> dict:
    """Map each sample with two or more haplotype assemblies to those assemblies."""
    by_sample = defaultdict(list)
    for assembly, identity in (source.get("assembly_identities") or {}).items():
        if identity.get("haplotype"):
            by_sample[identity["sample"]].append(assembly)
    return {s: sorted(a) for s, a in sorted(by_sample.items()) if len(a) >= 2}


def _flank_markers(neighbors: dict, exclude: set) -> dict:
    """Keep neighboring families that occur once and are not the pair's own."""
    counts = Counter(neighbors.values())
    return {
        family: pos
        for pos, family in neighbors.items()
        if family and family not in exclude and counts[family] == 1
    }


def _loci(folder, assemblies):
    """Read native loci of the phased assemblies from the neighborhood index."""
    locus_of, neighbors, families = {}, {}, {}
    with gzip.open(folder / "loci.tsv.gz", "rt") as stream:
        for serial, row in enumerate(DictReader(stream, delimiter="\t"), 1):
            if row["assembly"] not in assemblies:
                continue
            for protein in row["proteins"].split(","):
                locus_of[protein] = serial
            neighbors[serial] = {
                int(k): v for k, v in json.loads(row["neighbors"]).items()
            }
            families[serial] = set(row["family"].split(","))
    return locus_of, neighbors, families


def call_allele_pairs(search, source, ids, lengths, folder, out=None):
    """Call allelic pairs between the haplotypes of each phased sample.

    Parameters
    ----------
    search : pathlib.Path
        Directory of the completed ``twig search``.
    source : dict
        The search receipt, with ``assemblies`` and ``assembly_identities``.
    ids : list of tuple
        ``(assembly, protein_id)`` for every searched protein, in search order
        (before haplotypes are pooled).
    lengths : list of numpy.ndarray
        Protein lengths for each searched assembly, in search order.
    folder : pathlib.Path
        Native neighborhood folder written by ``twig graft``.
    out : pathlib.Path, optional
        Write ``allele-pairs.tsv.gz`` here.

    Returns
    -------
    list of tuple
        ``(sample, protein_a, protein_b, bitscore, matched_flanks)`` for each
        allelic pair.
    """
    phased = _phased(source)
    if not phased:
        return []
    order = [s["assembly"] for s in source["assemblies"]]
    position = {a: i for i, a in enumerate(order)}
    offset = np.cumsum([0, *map(len, lengths)])
    hits = _hit_index(source)
    wanted = {a for assemblies in phased.values() for a in assemblies}
    locus_of, neighbors, families = _loci(folder, wanted)

    def best(i, j):
        h = hits[i, j]
        matrix = _read_block(
            search / h["path"], h["sha256"], (len(lengths[i]), len(lengths[j])), False
        )
        return _best(matrix)

    pairs = []
    for sample, assemblies in phased.items():
        found = 0
        for a, b in combinations(assemblies, 2):
            i, j = position[a], position[b]
            score, forward = best(i, j)
            _, backward = best(j, i)
            # Reciprocal unique best hits; _best leaves ties unmatched.
            query = np.flatnonzero(forward >= 0)
            query = query[backward[forward[query]] == query]
            candidates = {}
            for q in query:
                pa = ids[offset[i] + q][1]
                pb = ids[offset[j] + forward[q]][1]
                la, lb = locus_of.get(pa), locus_of.get(pb)
                if la is None or lb is None:
                    continue
                exclude = families[la] | families[lb]
                matched = _match(
                    _flank_markers(neighbors[la], exclude),
                    _flank_markers(neighbors[lb], exclude),
                )
                if not matched:
                    continue
                # Isoforms of one locus pair give one allelic pair: keep the
                # strongest protein hit so each gene pair votes once.
                key = (la, lb)
                if key not in candidates or score[q] > candidates[key][2]:
                    candidates[key] = (pa, pb, float(score[q]), matched)
            # A locus with two partners is ambiguous; keep only one-to-one pairs.
            uses = Counter(
                x for key in candidates for x in (("a", key[0]), ("b", key[1]))
            )
            for (la, lb), (pa, pb, s, matched) in sorted(candidates.items()):
                if uses["a", la] == 1 and uses["b", lb] == 1:
                    pairs.append((sample, pa, pb, s, matched))
                    found += 1
        logger.info(
            "{}: {:,} allelic pairs between {}", sample, found, ", ".join(assemblies)
        )
    return pairs


def write_allele_pairs(path, pairs, base, index):
    """Write allelic pairs with whether the baseline families keep them together."""
    with gzip.open(path, "xt") as stream:
        print(*FIELDS, sep="\t", file=stream)
        for sample, pa, pb, score, matched in pairs:
            print(
                sample,
                pa.split("__", 1)[0],
                pb.split("__", 1)[0],
                pa,
                pb,
                f"{score:g}",
                matched,
                int(base[index[pa]] == base[index[pb]]),
                sep="\t",
                file=stream,
            )
