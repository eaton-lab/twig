"""Measure ancestry, unrooted splits and local placement on the same tip sets."""

import argparse
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean

import numpy as np
import toytree
from twig.seqlab.align_calibrate import _codon_support

from .ml_trial import _alignment_inputs, _callable, _stages
from .placement import _fasta, _measure
from .score import _index, _read
from .simulate import _digest, _tsv
from .trees import _splits


def _columns(root, dest):
    histories, copies, source, sites = _alignment_inputs(root)
    output = []
    for r in _read(root / "scores/panel.tsv"):
        g = r["group"]
        h = histories[r["families"]]
        base = root / "standard"
        doc = json.loads((base / "twig-post" / g / "family.json").read_text())
        base = (base / doc["family"][5]).parents[2]
        evidence = base / "twig-pre" / g / "pre.nt.fa.homolog-blocks.json"
        receipt = json.loads(
            (base / "twig-align" / g / "aligned.nt.fa.engine.json").read_text()
        )
        if _digest(evidence) != receipt["pre_evidence_sha256"]:
            raise ValueError("Pretrim evidence changed")
        trim = json.loads(evidence.read_bytes())["sequences"]
        msas = _stages(root / "standard", g)
        raw = msas["raw"]
        scores = {}
        for arm in ["post", "edge"]:
            scores["raw"], scores[arm] = _measure(
                raw, msas[arm], trim, source, sites, copies
            )
        samples = {copies[n]["assembly"] for n in raw}
        for arm, msa in msas.items():
            shared, occupancy = _codon_support(msa, samples)
            output.append(
                dict(
                    group=g,
                    family=h["family"],
                    scenario=h["scenario"],
                    regime=h["regime"],
                    arm=arm,
                    tips=len(msa),
                    callable_nt=_callable(msa),
                    shared=shared,
                    occupancy=occupancy,
                    **scores[arm],
                )
            )
    _tsv(dest / "alignments.tsv", output)


def _attachment(truth, observed, tips, targets):
    """Check all three incident branches at the attachment on an unrooted tree."""
    if not targets:
        return None
    # The two other arms are the maximal nonempty sides disjoint from X.
    # Restrict comparisons to branches identifiable in the sampled tip set.
    sides = {side for split in truth for side in split if not side & targets}
    sides.update(frozenset([i]) for i in tips - targets)
    sides.discard(tips - targets)
    incident = [s for s in sides if not any(s < other for other in sides)]
    if len(incident) != 2 or incident[0] | incident[1] != tips - targets:
        raise ValueError("Unresolved attachment in simulated genealogy")
    required = {
        frozenset((frozenset(s), frozenset(tips - s)))
        for s in [targets, *incident]
        if min(len(s), len(tips - s)) >= 2
    }
    return int(required <= observed)


def _score(root, dest, partial=False):
    histories, copies, _ = _index(root)
    panel = {r["group"]: r["families"] for r in _read(root / "scores/panel.tsv")}
    design = {(r["group"], r["arm"]): r for r in _read(dest / "design.tsv")}
    columns = {(r["group"], r["arm"]): r for r in _read(dest / "alignments.tsv")}
    rows = []
    extras = (
        {r["group"]: r for r in _read(dest / "extra.tsv")}
        if (dest / "extra.tsv").exists() and not partial
        else {}
    )
    ranked = {} if partial else {r["group"]: r for r in _read(dest / "ranked.tsv")}
    for g, hid in panel.items():
        if partial and not (dest / "post" / "families" / g / "inference.json").exists():
            continue
        hist = histories[hid]
        genealogy = toytree.tree(hist["gene_tree"])
        path = root / "standard" / "twig-post" / g / "family.json"
        doc = json.loads(path.read_bytes())
        keep = {n for _, n, _, _, status in doc["copies"] if status == "retained"}
        aliases = {
            n: copies[n]["assembly"] + "__" + copies[n]["gene"] + ".1" for n in keep
        }
        tips = set(aliases.values())
        targets = {aliases[n] for n in keep if copies[n]["locus"] == "X"}
        if len(keep) != len(tips) or not tips <= set(genealogy.get_tip_labels()):
            raise ValueError("Lost or duplicated tips")
        expected = _splits(genealogy, tips)
        if len(expected) != len(tips) - 3:
            raise ValueError("Unresolved true history")
        ratio = int(columns[g, "post"]["callable_nt"]) / int(
            columns[g, "edge"]["callable_nt"]
        )
        for arm in ["post", "raw", "oracle", "edge", "extra", "ranked"]:
            if arm == "edge" and ratio > 0.5:
                continue
            if arm == "ranked":
                if g not in ranked:
                    continue
                tag = ranked[g]["orthogroup"]
                sha = ranked[g]["sha256"]
            elif arm == "extra":
                if g not in extras:
                    continue
                tag = extras[g]["orthogroup"]
                sha = extras[g]["sha256"]
            elif arm == "post":
                tag = g
                sha = doc["family"][6]
            else:
                tag = design[g, arm]["orthogroup"]
                sha = design[g, arm]["sha256"]
            folder = (
                dest
                / {"post": "post", "extra": "extended", "ranked": "ranked"}.get(
                    arm, "ml"
                )
                / "families"
                / tag
            )
            command = json.loads((folder / "command.json").read_bytes())
            record = json.loads((folder / "inference.json").read_bytes())
            treefile = folder / "gene-tree.nwk"
            if (
                record["alignment_sha256"] != sha
                or _digest(treefile) != record["tree_sha256"]
                or command["command"][1:]
                != [
                    "-s",
                    "input.fa",
                    "-st",
                    "DNA",
                    "-m",
                    "GTR+G4",
                    "-keep-ident",
                    "-nt",
                    "1",
                    "-seed",
                    "91357",
                    "--prefix",
                    "ml",
                ]
            ):
                raise ValueError(f"Tree input or model changed for {arm}/{g}")
            inferred = toytree.tree(treefile)
            # For the three expanded rosters, score only the induced tree on
            # matched tips after fitting with the additional copies present.
            if arm == "extra":
                full = _fasta(dest / "skip" / g / "filtered.nt.fa")
                if (
                    set(inferred.get_tip_labels()) != set(full)
                    or not keep < full.keys()
                ):
                    raise ValueError("Incomplete expanded roster")
                inferred = inferred.mod.prune(*sorted(keep))
            if inferred.ntips != len(keep) or set(inferred.get_tip_labels()) != keep:
                raise ValueError("Mismatched labels")
            observed = {
                frozenset(frozenset(aliases[n] for n in side) for side in split)
                for split in _splits(inferred, keep)
            }
            correct = len(expected & observed)
            rows.append(
                dict(
                    group=g,
                    family=hid,
                    scenario=hist["scenario"],
                    regime=hist["regime"],
                    arm=arm,
                    tips=len(tips),
                    post_fraction=ratio,
                    expected=len(expected),
                    correct=correct,
                    recall=correct / len(expected),
                    exact=int(expected == observed),
                    transferred=len(targets),
                    attachment=_attachment(expected, observed, tips, targets),
                    seconds=record["seconds"],
                )
            )
    if partial:
        dest = dest / "interim"
        dest.mkdir(exist_ok=True)
    _tsv(dest / "trees-comparison.tsv", rows)
    if not partial:
        rows += _policies(rows, dest)
    _summarize(rows, dest)


def _policies(rows, dest):
    """Replay two alignment policies from fits already made on the same groups."""
    table = {(r["group"], r["arm"]): r for r in rows}
    variants = {
        r["group"]: r["orthogroup"]
        for r in _read(dest / "design.tsv")
        if r["arm"] == "edge"
    }
    policy = []
    for rank in _read(dest / "ranks.tsv"):
        g = rank["group"]
        severe = g in variants
        if severe:
            # Reuse an edge tree only if the final CLI export is identical.
            full = _fasta(dest / "skip" / g / "filtered.nt.fa")
            edge = _fasta(dest / "comparisons" / (variants[g] + ".fa"))
            if not edge.items() <= full.items() or (len(full) > len(edge)) != (
                (g, "extra") in table
            ):
                raise ValueError("Unverified alternative membership")
        alt = "extra" if (g, "extra") in table else "edge" if severe else "ranked"
        for method, apply in [
            ("retry", severe and rank["winner"] == "profile-02"),
            ("family_score", rank["winner"] == "profile-02"),
        ]:
            arm = alt if apply else "post"
            policy.append(dict(table[g, arm], arm=method, source=arm))
    _tsv(dest / "policies.tsv", policy)
    return policy


def _summarize(rows, dest):
    # Resample histories together when MCL split one history across groups.
    rng = np.random.default_rng(48317)
    table = []
    for subset, rule in [
        ("all", lambda r: True),
        ("severe", lambda r: r["post_fraction"] <= 0.5),
        ("other", lambda r: r["post_fraction"] > 0.5),
        ("small", lambda r: r["tips"] <= 40),
        ("large", lambda r: r["tips"] > 40),
    ]:
        baseline = {
            r["group"]: r["correct"] for r in rows if r["arm"] == "post" and rule(r)
        }
        for arm in ["post", "raw", "oracle", "edge", "retry", "family_score"]:
            if arm == "edge" and subset != "severe":
                continue
            chosen = [r for r in rows if r["arm"] == arm and rule(r)]
            if not chosen:
                continue
            differences = defaultdict(list)
            for r in chosen:
                gap = r["correct"] - baseline[r["group"]]
                differences[r["family"]].append(gap / r["expected"])
            values = np.array([[sum(v), len(v)] for v in differences.values()])
            totals = values[rng.integers(len(values), size=(5000, len(values)))].sum(
                axis=1
            )
            lo, hi = np.quantile(100 * totals[:, 0] / totals[:, 1], [0.025, 0.975])
            table.append(
                dict(
                    panel=subset,
                    arm=arm,
                    groups=len(chosen),
                    histories=len(differences),
                    mean_split_pct=round(100 * mean(r["recall"] for r in chosen), 3),
                    gain_pp=round(100 * sum(values[:, 0]) / len(chosen), 3),
                    low=round(lo, 3),
                    high=round(hi, 3),
                    better=sum(r["correct"] > baseline[r["group"]] for r in chosen),
                    worse=sum(r["correct"] < baseline[r["group"]] for r in chosen),
                    exact=sum(r["exact"] for r in chosen),
                    attachment=sum(r["attachment"] or 0 for r in chosen),
                    assessed=sum(r["attachment"] is not None for r in chosen),
                )
            )
    _tsv(dest / "summary.tsv", table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=["columns", "trees", "interim"])
    parser.add_argument("root", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.step == "columns":
        _columns(args.root, args.out)
    else:
        _score(args.root, args.out, args.step == "interim")
