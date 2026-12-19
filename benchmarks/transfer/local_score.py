"""Score both unchanged and locally checked post-filter policies on held-out families."""

import argparse
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean

import numpy as np
import toytree
from twig.seqlab.local_homology import _check_blocks

from .adaptive import _tree
from .local_post import _batches, _panel
from .ml_score import _attachment
from .ml_trial import _alignment_inputs
from .placement import _fasta, _measure
from .simulate import _digest, _tsv
from .trees import _splits


def _summarize(root, rows, trees):
    results = []
    metrics = ["precision", "recall", "f1"]
    if trees:
        metrics += ["split_recall", "exact"]
    for metric in metrics:
        reference = {r["group"]: r[metric] for r in rows if r["arm"] == "default"}
        for mode in ("default", "adaptive", "checked"):
            selected = [r for r in rows if r["arm"] == mode]
            # MCL can split one genealogy across multiple groups. Resample
            # those groups as a unit when estimating the paired interval.
            deltas = defaultdict(list)
            for r in selected:
                deltas[r["history"]].append(r[metric] - reference[r["group"]])
            values = np.array([(sum(d), len(d)) for d in deltas.values()])
            rng = np.random.default_rng(734712)
            totals = values[rng.integers(len(values), size=(5000, len(values)))].sum(
                axis=1
            )
            lo, hi = np.quantile(100 * totals[:, 0] / totals[:, 1], [0.025, 0.975])
            diffs = [d for group in deltas.values() for d in group]
            results.append(
                dict(
                    metric=metric,
                    arm=mode,
                    groups=len(selected),
                    histories=len(values),
                    percent=100 * mean(r[metric] for r in selected),
                    gain_pp=100 * mean(diffs),
                    low=lo,
                    high=hi,
                    better=sum(x > 0 for x in diffs),
                    worse=sum(x < 0 for x in diffs),
                )
            )
    _tsv(root / ("summary.tsv" if trees else "alignment-summary.tsv"), results)


def _run(root, trees):
    histories, copies, source, sites = _alignment_inputs(root)
    paths = _batches(root)
    rows = []
    details = {}
    for g, hid, folder, report in _panel(root):
        history = histories[hid]
        if history["fold"] != "test":
            raise ValueError("Unblinded family")
        variants = folder / "filtered.candidates"
        checked, evidence = _check_blocks(
            variants,
            {},
            report["candidates"],
            report.get("local_homology", {}).get("initial", report["selected"]),
        )
        if evidence["status"] == "veto":
            # A weak block needs a third real post pass. Never score a
            # hypothetical whole-family fallback as local trimming.
            if "local" not in report["candidates"]:
                raise ValueError(
                    f"{g}: run with --check-recovered-blocks to evaluate weak blocks"
                )
            checked = report["selected"]
            evidence = report["local_homology"]
        details[g] = evidence
        selections = {
            "default": "configured",
            "adaptive": evidence["initial"],
            "checked": checked,
        }
        files = {
            name: variants / name / "filtered.nt.fa"
            for name in set(selections.values())
        }
        keep = set.intersection(*(set(_fasta(path)) for path in files.values()))
        aliases = {
            n: copies[n]["assembly"] + "__" + copies[n]["gene"] + ".1" for n in keep
        }
        tips = set(aliases.values())
        targets = {aliases[n] for n in keep if copies[n]["locus"] == "X"}
        expected = _splits(toytree.tree(history["gene_tree"]), tips)
        if len(keep) != len(tips) or len(expected) != len(tips) - 3:
            raise ValueError(f"{g}: unresolved truth")
        attempt = folder.parents[1]
        raw = _fasta(attempt / "twig-align" / g / "aligned.nt.fa")
        pre = attempt / "twig-pre" / g / "pre.nt.fa.homolog-blocks.json"
        engine = json.loads(
            (attempt / "twig-align" / g / "aligned.nt.fa.engine.json").read_text()
        )
        if _digest(pre) != engine["pre_evidence_sha256"]:
            raise ValueError(f"{g}: changed pretrim history")
        trim = json.loads(pre.read_text())["sequences"]
        outcomes = {}
        for name, path in files.items():
            post = _fasta(path)
            _, score = _measure(raw, post, trim, source, sites, copies)
            outcome = dict(
                copies=len(post),
                acquired=sum(copies[n]["locus"] == "X" for n in post),
                **score,
            )
            if trees:
                observed = _tree(paths[g, name], path, keep, aliases)
                outcome.update(
                    split_recall=len(expected & observed) / len(expected),
                    exact=int(expected == observed),
                    attachment=_attachment(expected, observed, tips, targets),
                )
            outcomes[name] = outcome
        for mode, name in selections.items():
            rows.append(
                dict(
                    group=g,
                    history=hid,
                    regime=history["regime"],
                    scenario=history["scenario"],
                    arm=mode,
                    selected=name,
                    local_status=evidence["status"],
                    matched_tips=len(tips),
                    **outcomes[name],
                )
            )
    (root / "local-checks.json").write_text(json.dumps(details, indent=2) + "\n")
    _tsv(root / ("paired.tsv" if trees else "codons.tsv"), rows)
    _summarize(root, rows, trees)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--trees", action="store_true")
    args = parser.parse_args()
    _run(args.root, args.trees)
