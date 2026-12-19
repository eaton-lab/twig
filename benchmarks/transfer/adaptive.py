"""Validate adaptive post filters against unseen site histories and unrooted trees."""

import argparse
import json
from pathlib import Path

import toytree

from .ml_score import _attachment, _summarize
from .ml_trial import _alignment_inputs, _handoff
from .placement import _fasta, _measure
from .score import _index, _read
from .simulate import _digest, _tsv
from .trees import _splits


def _path(project, group):
    receipt = project / "twig-post" / group / "family.json"
    row = json.loads(receipt.read_bytes())["family"]
    if row[1:3] != ["completed", "eligible"]:
        raise ValueError(f"{group} unavailable in {project}")
    path = project / row[5]
    if _digest(path) != row[6]:
        raise ValueError(f"{group} invalid checksum")
    return path


def _pairs(root, partial=False):
    for row in _read(root / "scores/panel.tsv"):
        g = row["group"]
        project = root / "standard"
        if (root / "retry" / "twig-post" / g / "family.json").exists():
            project = root / "retry"
        baseline = _path(project, g)
        if (
            partial
            and not (root / "adaptive" / "twig-post" / g / "family.json").exists()
        ):
            continue
        if (
            partial
            and json.loads(
                (root / "adaptive" / "twig-post" / g / "family.json").read_bytes()
            )["family"][1]
            != "completed"
        ):
            continue
        adaptive = _path(root / "adaptive", g)
        report = json.loads(adaptive.with_name("filtered.adaptive.json").read_bytes())
        # If a separate baseline run differs upstream, use the within-run
        # control for both scores. Require a new tree for that alignment.
        aligned = adaptive.resolve().parents[2] / "twig-align" / g / "aligned.nt.fa"
        matched = _digest(aligned) == _digest(
            baseline.resolve().parents[2] / "twig-align" / g / "aligned.nt.fa"
        )
        if not matched:
            if report["selected"] != "configured":
                raise ValueError(f"{g}: both candidate trees need new inference")
            baseline = (
                adaptive.resolve().parent
                / "filtered.candidates/configured/filtered.nt.fa"
            )
        # Do not credit a different upstream alignment as a post-filter gain.
        for candidate, path in [
            ("configured", baseline),
            (report["selected"], adaptive),
        ]:
            for kind in ("nt", "aa"):
                if (
                    _digest(path.with_name(f"filtered.{kind}.fa"))
                    != report["candidates"][candidate][kind + "_sha256"]
                ):
                    raise ValueError(f"{g}: inconsistent {candidate} {kind} export")

        yield (
            g,
            row["families"],
            baseline,
            adaptive,
            report,
            aligned,
            project.name if matched else "paired",
        )


def _prepare(root, early):
    _, copies, _ = _index(root)
    variants = {
        (g, "adaptive"): _fasta(alt)
        for g, _, base, alt, _, _, project in _pairs(root, early)
        if project == "paired" or _digest(base) != _digest(alt)
    }
    prior = sorted(root.glob("early*.tsv"))
    name = ("early" + (str(len(prior)) if prior else "")) if early else "changes"
    for batch in prior:
        for r in _read(batch):
            variants.pop((r["group"], "adaptive"))
    if variants:
        _handoff(variants, copies, root / name, root / (name + ".tsv"))


def _tree(folder, path, keep, aliases):
    record = json.loads((folder / "inference.json").read_bytes())
    treefile = folder / "gene-tree.nwk"
    if (
        record["alignment_sha256"] != _digest(path)
        or _digest(treefile) != record["tree_sha256"]
    ):
        raise ValueError(f"Stale tree {folder}")
    tree = toytree.tree(treefile)
    if tree.ntips != len(_fasta(path)) or set(tree.get_tip_labels()) != set(
        _fasta(path)
    ):
        raise ValueError(f"Changed samples {folder}")
    return {
        frozenset(frozenset(aliases[n] for n in side) for side in split)
        for split in _splits(tree, keep)
    }


def _evaluate(root, trees):
    histories, copies, source, sites = _alignment_inputs(root)
    changes = {}
    for label in ["changes", *(p.stem for p in root.glob("early*.tsv"))]:
        if trees and (root / (label + ".tsv")).exists():
            for r in _read(root / (label + ".tsv")):
                changes[r["group"]] = (
                    root / (label + "-trees") / "families" / r["orthogroup"]
                )
    rows = []
    for g, hid, baseline, adaptive, report, raw, project in _pairs(root):
        hist = histories[hid]
        if hist["fold"] != "test":
            raise ValueError("Train/test contamination")
        before = _fasta(raw)
        trim = json.loads(
            (
                raw.parents[2] / "twig-pre" / g / "pre.nt.fa.homolog-blocks.json"
            ).read_bytes()
        )["sequences"]
        # Compare tree splits only where the underlying labels are shared.
        # Alignment recall, in contrast, includes every pre-post-filter row.
        keep = set(_fasta(baseline)) & set(_fasta(adaptive))
        aliases = {
            n: copies[n]["assembly"] + "__" + copies[n]["gene"] + ".1" for n in keep
        }
        tips = set(aliases.values())
        targets = {aliases[n] for n in keep if copies[n]["locus"] == "X"}
        genealogy = toytree.tree(hist["gene_tree"])
        expected = _splits(genealogy, tips)
        if len(keep) != len(tips) or len(expected) != len(tips) - 3:
            raise ValueError(f"Invalid induced tree {g}")
        trials = report["candidates"]
        configured = trials["configured"]["stages"]
        fraction = (
            configured["final_export"]["callable_nt"]
            / configured["edge_trim"]["callable_nt"]
        )
        for arm, path in [("post", baseline), ("family_score", adaptive)]:
            msa = _fasta(path)
            _, score = _measure(before, msa, trim, source, sites, copies)
            row = dict(
                group=g,
                family=hid,
                scenario=hist["scenario"],
                regime=hist["regime"],
                arm=arm,
                control=project,
                selected=report["selected"],
                tips=len(tips),
                post_fraction=fraction,
                copies=len(msa),
                acquired_copies=sum(copies[k]["locus"] == "X" for k in msa),
                **{"codon_" + k: v for k, v in score.items()},
            )
            if trees:
                folder = (
                    root
                    / ("post" if project == "standard" else "post-retry")
                    / "families"
                    / g
                )
                if project == "paired" or (arm == "family_score" and g in changes):
                    folder = changes[g]
                observed = _tree(folder, path, keep, aliases)
                correct = len(expected & observed)
                row.update(
                    correct=correct,
                    expected=len(expected),
                    recall=correct / len(expected),
                    exact=int(expected == observed),
                    attachment=_attachment(expected, observed, tips, targets),
                )
            rows.append(row)
    _tsv(root / ("paired.tsv" if trees else "codons.tsv"), rows)
    if trees:
        _summarize(rows, root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=["early", "prepare", "codons", "trees"])
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    if args.step in {"prepare", "early"}:
        _prepare(args.root, args.step == "early")
    else:
        _evaluate(args.root, args.step == "trees")
