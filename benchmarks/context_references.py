"""Compare reference-only votes against hidden native gene labels on the 15-genome panel."""

import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

from family_context import _table
from twig.seqlab.diamond_pw import _hit_index
from twig.seqlab.families import _load_search
from twig.seqlab.family_context import _checked
from twig.seqlab.family_graph import _read_block
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

# Pick relatives by assemblyomy before measuring which placements succeed.
_PANEL = {
    "Ipomoea": ("Cuscuta", "Solanum"),
    "Cuscuta": ("Ipomoea", "Solanum"),
    "Solanum": ("Ipomoea", "Cuscuta"),
    "Mimulus": ("Salvia", "Lindenbergia"),
    "Salvia": ("Mimulus", "Lindenbergia"),
    "Pedicularis": ("Melampyrum", "Lindenbergia"),
    "Orobanche": ("Striga", "Lindenbergia"),
    "Striga": ("Orobanche", "Lindenbergia"),
    "Lindenbergia": ("Pedicularis", "Mimulus"),
}


def _predict(matrix, queries, targets, reference_loci):
    """Use only reference annotations. Unknown competing hits still veto certainty."""
    placements = {}
    for i, q in enumerate(queries):
        lower, upper = matrix.indptr[i : i + 2]
        if lower == upper:
            continue
        values = matrix.data[lower:upper]
        best = values.max()
        ids = matrix.indices[lower:upper][values >= 0.90 * best]
        candidate = {reference_loci.get(targets[j]) for j in ids}
        if len(candidate) == 1 and None not in candidate:
            placements[q] = next(iter(candidate))
    return placements


def _vote(u, v, ref):
    if u not in ref or v not in ref:
        return "?"
    return "same" if ref[u] == ref[v] else "distinct"


def _consensus(votes, minimum):
    known = [v for v in votes if v != "?"]
    return known[0] if len(known) >= minimum and len(set(known)) == 1 else "?"


def _challenges(matrix, proteins, genes, groups):
    """Select one hard same-locus and one close distinct-locus pair per parent and family."""
    best = {}
    for i, u in enumerate(proteins):
        if u not in genes or u not in groups:
            continue
        lo, hi = matrix.indptr[i : i + 2]
        for j, score in zip(matrix.indices[lo:hi], matrix.data[lo:hi]):
            v = proteins[j]
            if v not in genes or groups[u] != groups.get(v) or u == v:
                continue
            same = genes[u] == genes[v]
            # Stress the most divergent detected isoform pair, and the
            # highest-scoring other parent. Deduplicate reciprocal pairs.
            key = groups[u], genes[u], same
            choice = (score if same else -score, *sorted((u, v)))
            if key not in best or choice < best[key]:
                best[key] = choice
    return sorted({(u, v) for _, u, v in best.values()})


def _trial(root, archive, out):
    search = root / "search"
    fam = root / "families"
    meta = json.loads((fam / "twig-families.json").read_text())
    pin = meta["memberships_sha256"]
    if pin != json.loads((archive / "report.json").read_text())["memberships_sha256"]:
        raise TwigError("Mismatched archive")
    _checked(search / "search.json", meta["search_sha256"])
    source, ids, lengths = _load_search(search)
    hits = _hit_index(source)
    names = [s["assembly"] for s in source["samples"]]
    index = {name.split("_")[0]: i for i, name in enumerate(names)}
    if len(index) != len(names):
        raise TwigError("Expected distinct genera in the trial")
    proteins = defaultdict(list)
    for name, pid in ids:
        proteins[name].append(pid)
    members = _checked(fam / "memberships.tsv", pin)
    with members.open() as f:
        groups = {
            r["protein_id"]: r["orthogroup"]
            for r in csv.DictReader(f, delimiter="\t")
            if r["orthogroup"]
        }
    loci = defaultdict(dict)
    with gzip.open(archive / "loci.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            for pid in r["proteins"].split(","):
                sample = r["assembly"]
                if (
                    pid in loci[sample]
                    or not pid.startswith(sample + "__")
                    or groups[pid] not in r["family"].split(",")
                ):
                    raise TwigError("Invalid native gene link")
                loci[sample][pid] = (r["contig"], r["gene"])
    totals = defaultdict(Counter)

    def block(i, j):
        h = hits[i, j]
        return _read_block(
            search / h["path"], h["sha256"], (len(lengths[i]), len(lengths[j])), i == j
        )

    def records():
        for genus, (near, second) in _PANEL.items():
            i = index[genus]
            target = names[i]
            refs = [names[index[g]] for g in (near, second, "Arabidopsis")]
            if target in refs or len(set(refs)) != 3:
                raise TwigError("Invalid held-out reference panel")
            # Freeze all placements before looking at the target gene labels.
            predictions = [
                _predict(
                    block(i, names.index(r)), proteins[target], proteins[r], loci[r]
                )
                for r in refs
            ]
            pairs = _challenges(block(i, i), proteins[target], loci[target], groups)
            print(target, refs, len(pairs), flush=True)
            for u, v in pairs:
                votes = [_vote(u, v, p) for p in predictions]
                truth = "same" if loci[target][u] == loci[target][v] else "distinct"
                calls = dict(
                    near=votes[0],
                    second=votes[1],
                    distant=votes[2],
                    near_distant=_consensus((votes[0], votes[2]), 1),
                    two_relatives=_consensus(votes[:2], 1),
                    any_clear=_consensus(votes, 1),
                    confirmed=_consensus(votes, 2),
                )
                for method, val in calls.items():
                    totals[target, truth, method][
                        "abstain"
                        if val == "?"
                        else "agree"
                        if val == truth
                        else "wrong"
                    ] += 1
                yield dict(
                    sample=target,
                    family=groups[u],
                    first=u,
                    other=v,
                    truth=truth,
                    **calls,
                )

    _table(out / "challenges.tsv", records())
    _checked(members, pin)
    _table(
        out / "votes.tsv",
        (
            dict(
                sample=s,
                truth=t,
                method=m,
                agree=c["agree"],
                wrong=c["wrong"],
                abstain=c["abstain"],
            )
            for (s, t, m), c in sorted(totals.items())
        ),
    )
    if {k[0] for k in totals} != {names[index[g]] for g in _PANEL}:
        raise TwigError("A held-out sample was not tested")
    (out / "references.json").write_text(
        json.dumps(
            dict(
                panel=_PANEL,
                distant="Arabidopsis",
                memberships=pin,
                archive=digest_file(archive / "loci.tsv.gz"),
                votes=digest_file(out / "votes.tsv"),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("-o", type=Path, required=True)
    args = parser.parse_args()
    args.o.mkdir()
    _trial(args.root, args.archive, args.o)
