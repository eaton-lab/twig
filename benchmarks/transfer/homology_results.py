"""Verify fitted sequences and score marginal changes per synthetic family."""

import argparse
import json
from pathlib import Path
from statistics import mean

import toytree

from .adaptive import _tree
from .homology_score import _cases
from .indel_results import _ancestry, _metrics, _interval
from .placement import _fasta, _column_map
from .score import _read
from .simulate import _digest, _tsv
from .trees import _splits


def _columns(raw, primary, expanded, preview, edits):
    """Trace preview positions through the two exports before repeated sites are lost."""
    sources = {"primary": primary, "skip-trimal": expanded}
    indices = {
        k: {j: i for i, j in _column_map(raw, msa).items()}
        for k, msa in sources.items()
    }
    output = {}
    for j, (source, k) in enumerate(edits["columns"], 1):
        i = indices[source][k]
        if i <= output.get(j - 1, 0):
            raise ValueError("Non-monotone source coordinates")
        output[j] = i
        for n, row in preview.items():
            original = raw[n][3 * i - 3 : 3 * i]
            expected = sources[source][n][3 * k - 3 : 3 * k]
            masked = source == "primary" and any(
                a <= k <= b for a, b in edits["masks"].get(n, {}).get("intervals", [])
            )
            if original != expected or row[3 * j - 3 : 3 * j] != (
                "NNN" if masked else expected
            ):
                raise ValueError("Unexpected preview residue")
    if len(output) * 3 != len(next(iter(preview.values()))):
        raise ValueError("Incomplete preview map")
    return output


def _evaluate(root, trees):
    variants = {}
    fits = {}
    for batch in ("baseline", "trial"):
        folder = root / batch
        for r in _read(folder / "arms.tsv"):
            variants[r["group"], r["arm"]] = (r["source"], r["fit"])
        for r in _read(folder / "design.tsv"):
            g = r["orthogroup"]
            path = folder / "inputs" / f"{g}.fa"
            if _digest(path) != r["sha256"]:
                raise ValueError("Changed inference input")
            fits[batch, r["group"], r["arm"]] = (path, folder / "trees/families" / g)
    results = []
    for g, folder, truth, arms, report in _cases(root):
        raw = _fasta(folder / "aligned.nt.fa")
        lookup = _ancestry(raw, truth["sites"])
        tips = set(raw)
        expected = _splits(toytree.tree(truth["tree"]), tips)
        if len(expected) != 13:
            raise ValueError("Incomplete tree truth")
        scored = {}
        maps = {}
        expanded = _fasta(folder / "filtered.candidates/skip-trimal/filtered.nt.fa")
        for mode in ("insertions", "blocks", "copies", "combined"):
            out = root / "trial/evidence" / g / mode
            evidence = json.loads((out / "evidence.json").read_bytes())
            arms[mode] = (
                _fasta(out / "filtered.nt.fa")
                if evidence.get("preview")
                else arms["adaptive"]
            )
            if evidence.get("preview"):
                maps[mode] = _columns(
                    raw, arms["adaptive"], expanded, arms[mode], evidence
                )
        inferred = {}
        for arm in sorted(arms, key=lambda k: k != "adaptive"):
            msa = arms[arm]
            bucket, original = variants[g, arm]
            path, work = fits[bucket, g, original]
            if set(msa) != tips or _fasta(path) != msa:
                raise ValueError("Different tips or sites")
            if path not in scored:
                m = _metrics(raw, msa, truth, lookup, source_columns=maps.get(arm))
                if m["ambiguous"]:
                    raise ValueError(f"Ambiguous column placement {g}/{arm}")
                if trees:
                    inferred[path] = _tree(work, path, tips, {n: n for n in tips})
                scored[path] = m
            row = dict(
                group=g,
                arm=arm,
                challenge=truth["challenge"],
                gaps=truth["gaps"],
                pattern=truth["pattern"],
                regime=truth["regime"],
                changed=int(msa != arms["adaptive"]),
                **scored[path],
            )
            if trees:
                baseline = fits["baseline", g, variants[g, "adaptive"][1]][0]
                tree = inferred[path]
                row.update(
                    exact=int(tree == expected),
                    splits=len(tree & expected),
                    rf_to_adaptive=len(tree ^ inferred[baseline]),
                )
            results.append(row)
    return results


def _summarize(root, trees):
    data = _evaluate(root, trees)
    prefix = "final" if trees else "alignment"
    _tsv(root / f"{prefix}-families.tsv", data)
    baseline = {d["group"]: d for d in data if d["arm"] == "adaptive"}
    out = []
    for challenge in ("all", "clean", "shared", "partial", "light", "heavy"):
        for arm in dict.fromkeys(d["arm"] for d in data):
            rows = [
                d
                for d in data
                if d["arm"] == arm and challenge in ("all", d["challenge"], d["gaps"])
            ]
            rec = dict(
                challenge=challenge,
                arm=arm,
                n=len(rows),
                **{
                    k: mean(r[k] for r in rows)
                    for k in ("precision", "recall", "f1", "fast_recall")
                },
                **{
                    k: sum(r[k] for r in rows)
                    for k in (
                        "changed",
                        "inserted",
                        "insertions",
                        "tp",
                        "fp",
                        "foreign",
                        "fast",
                    )
                },
            )
            if trees:
                rec.update(
                    exact=sum(d["exact"] for d in rows),
                    split_recall=mean(d["splits"] / 13 for d in rows),
                    different_trees=sum(d["rf_to_adaptive"] > 0 for d in rows),
                )
            for key in ["f1", "exact", "splits"] if trees else ["f1"]:
                diffs = [r[key] - baseline[r["group"]][key] for r in rows]
                rec[key + "_wins"] = sum(i > 0 for i in diffs)
                rec[key + "_losses"] = sum(i < 0 for i in diffs)
                if challenge == "all":
                    rec[key + "_lo"], rec[key + "_hi"] = _interval(diffs)
                else:
                    rec[key + "_lo"] = rec[key + "_hi"] = ""
            out.append(rec)
    _tsv(root / f"{prefix}-summary.tsv", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--trees", action="store_true")
    args = parser.parse_args()
    _summarize(args.root, args.trees)
