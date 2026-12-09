"""Evaluate gene-tree root edges against an independently rooted species tree."""

import csv
import inspect
import json
import math
import shutil
import sys
from argparse import Namespace
from collections import defaultdict
from pathlib import Path

import toytree

from twig.seqlab.align_review import _index, _rows
from twig.treelab.root_checks import _check_tip_map, _edges, _restore_support, _side
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file


def _restrict(side, universe, shared):
    """Project a root split, retaining an empty result for a lost terminal root."""
    if not set(shared) <= set(universe) or not set(side) <= set(universe):
        raise TwigError("Split or shared copies absent from the gene tree")
    projected = _side(set(side).intersection(shared), set(shared))
    return projected or None


def _evaluate(tree, species, mapping, weights):
    tips, support = _edges(tree)
    if tree.is_rooted():
        raise TwigError("Expected an unrooted tree-infer gene tree")
    taxa = species.get_tip_labels()
    if not species.is_rooted() or len(set(taxa)) != len(taxa) or "" in taxa:
        raise TwigError("A rooted species tree with unique named tips is required")
    _check_tip_map(tips, mapping)
    if not set(mapping.values()) <= set(taxa):
        raise TwigError("Missing or inconsistent per-copy taxon mapping")
    if len(weights) != 3 or any(not math.isfinite(w) or w < 0 for w in weights):
        raise TwigError("Supply three finite nonnegative reconciliation weights")
    method = getattr(tree.mod, "root_on_minimal_dlc", None)
    if method is None:
        raise TwigError("This operation requires ToyTree with root_on_minimal_dlc")
    rooted, stats = method(
        species,
        imap=mapping,
        weight_duplications=weights[0],
        weight_losses=weights[1],
        weight_coalescences=weights[2],
        return_stats=True,
    )
    _restore_support(rooted, tips, support)
    edges = []
    best = set(stats["tied_best_edge_idxs"])
    for r in stats["score_table"].itertuples(index=False):
        edges.append(
            dict(
                side=list(_side(tree[r.edge_idx].get_leaf_names(), tips)),
                duplications=r.duplications,
                losses=r.losses,
                extra_lineages=r.coalescences,
                cost=r.score,
                optimal=r.edge_idx in best,
                displayed=r.edge_idx == stats["best_edge_idx"],
            )
        )
    if {tuple(e["side"]) for e in edges} != support.keys() or len(edges) != len(
        support
    ):
        raise TwigError("Incomplete root-edge enumeration")
    # A tree with the correct tips and splits could still be rooted on the
    # wrong edge. Verify the displayed bipartition independently of node order.
    displayed = next(tuple(e["side"]) for e in edges if e["displayed"])
    if _side(rooted.treenode.children[0].get_leaf_names(), tips) != displayed:
        raise TwigError("Displayed root differs from its scored edge")
    minimum = min(e["cost"] for e in edges)
    # ToyTree treats numerically indistinguishable scores as ties. Report
    # separation from the first edge outside that tied set for float weights.
    second = min((e["cost"] for e in edges if not e["optimal"]), default=None)
    return rooted, dict(
        tips=sorted(tips),
        edges=edges,
        minimum=minimum,
        tied_optima=len(best),
        next_cost_gap=second - minimum if second is not None else None,
    )


def _inferred_ledgers(trees_path, copies_path):
    """Bind retained protein IDs to the exact inferred tree and source taxon."""
    trees = _index(
        _rows(trees_path, "orthogroup status tree tree_sha256 tips"), "orthogroup"
    )
    mapping = defaultdict(dict)
    copies = list(
        _rows(copies_path, "orthogroup protein_id taxon in_inferred_tree tree_sha256")
    )
    seen = set()
    for r in copies:
        g, n = r["orthogroup"], r["protein_id"]
        if (
            (g, n) in seen
            or not n
            or g not in trees
            or r["in_inferred_tree"] not in ("True", "False")
            or r["tree_sha256"] != trees[g]["tree_sha256"]
        ):
            raise TwigError(f"Inconsistent copy record for {g}/{n}")
        seen.add((g, n))
        if r["in_inferred_tree"] == "True":
            mapping[g][n] = r["taxon"]
    return trees, copies, mapping


def run_tree_root(args: Namespace) -> Path:
    """Score every edge of each completed tree and retain alignment-level evidence.

    Args
    ----
    args : Namespace
        Tree-infer directory, rooted species Newick, duplication, loss and
        extra-lineage weights, and a fresh destination directory.

    Returns
    -------
    Path
        Directory with immutable input snapshots, per-edge costs, per-copy
        results, representative rooted Newicks and a completion receipt.

    Raises
    ------
    TwigError
        If the source handoff is incomplete, a checksum or mapping differs,
        or rerooting alters tip identity, topology or support.
    OSError
        If an input or output cannot be accessed.
    """
    src = args.inferred.resolve()
    out = args.output.resolve()
    species_path = args.species_tree.resolve()
    if json.loads((src / "run.json").read_text())["status"] != "completed":
        raise TwigError("Incomplete tree-infer run")
    trees_path = src / "trees.tsv"
    copies_path = src / "copies.tsv"
    pins = {
        str(p): digest_file(p)
        for p in [src / "run.json", trees_path, copies_path, species_path]
    }
    trees, copies, mapping = _inferred_ledgers(trees_path, copies_path)
    if out.exists():
        raise TwigError(f"Choose a new output directory: {out}")
    out.mkdir(parents=True)
    meta = dict(
        inferred=str(src),
        sources=pins,
        weights=list(args.weights),
        toytree=toytree.__version__,
    )
    _atomic_json(out / "run.json", dict(meta, status="running"))
    try:
        species_snapshot = out / "species.nwk"
        shutil.copyfile(species_path, species_snapshot)
        if digest_file(species_snapshot) != pins[str(species_path)]:
            raise TwigError("Species tree changed during snapshot")
        species = toytree.tree(species_snapshot)
        if not species.is_rooted() or species.ntips != len(
            set(species.get_tip_labels())
        ):
            raise TwigError("A rooted species tree with unique tips is required")
        implementation = getattr(species.mod, "root_on_minimal_dlc", None)
        if implementation is None:
            raise TwigError("This operation requires ToyTree with root_on_minimal_dlc")
        location = inspect.getsourcefile(inspect.unwrap(implementation))
        meta["root_implementation_sha256"] = (
            digest_file(Path(location)) if location else None
        )
        print(
            f"[tree-root] Checking {len(trees)} families against {species.ntips} species tips; weights={tuple(args.weights)}.",
            file=sys.stderr,
        )
        summaries = {}
        for g, r in trees.items():
            if r["status"] == "held" and not mapping[g] and not r["tree"]:
                continue
            source = (src / r["tree"]).resolve()
            if r["status"] != "completed" or not source.is_relative_to(src):
                raise TwigError(f"Invalid source tree for {g}")
            work = out / g
            work.mkdir()
            snap = work / "unrooted.nwk"
            shutil.copyfile(source, snap)
            if digest_file(snap) != r["tree_sha256"]:
                raise TwigError(f"{g}: source tree checksum mismatch")
            tree = toytree.tree(snap, internal_labels="name")
            if tree.ntips != int(r["tips"]):
                raise TwigError(f"{g}: unexpected tip count")
            rooted, stats = _evaluate(tree, species, mapping[g], args.weights)
            target = work / "rooted.nwk"
            rooted.write(target, internal_labels="name", internal_labels_formatter=None)
            published = toytree.tree(target, internal_labels="name")
            expected_root = next(
                tuple(e["side"]) for e in stats["edges"] if e["displayed"]
            )
            if (
                _edges(published) != _edges(tree)
                or not published.is_rooted()
                or _side(
                    published.treenode.children[0].get_leaf_names(), set(stats["tips"])
                )
                != expected_root
            ):
                raise TwigError(f"{g}: serialized tree lost splits, support or tips")
            _atomic_json(work / "edges.json", stats)
            summaries[g] = dict(
                root_optima=stats["tied_optima"],
                root_minimum=stats["minimum"],
                root_gap=stats["next_cost_gap"],
                root_evidence=f"{g}/edges.json",
                rooted_tree_sha256=digest_file(target),
            )
            if len(summaries) % 50 == 0:
                print(
                    f"[tree-root] Verified {len(summaries)} rooted families.",
                    file=sys.stderr,
                )
        extras = [
            "root_optima",
            "root_minimum",
            "root_gap",
            "root_evidence",
            "rooted_tree_sha256",
        ]
        with copies_path.open() as f:
            fields = next(csv.reader(f, delimiter="\t"))
        with (out / "copies.tsv").open("x") as f:
            w = csv.DictWriter(
                f, fieldnames=fields + extras, delimiter="\t", lineterminator="\n"
            )
            w.writeheader()
            for r in copies:
                w.writerow(
                    {
                        **r,
                        **(
                            summaries[r["orthogroup"]]
                            if r["in_inferred_tree"] == "True"
                            else {}
                        ),
                    }
                )
        if any(digest_file(Path(p)) != s for p, s in pins.items()):
            raise TwigError("Source changed during rooting")
        _atomic_json(
            out / "run.json", dict(meta, status="completed", families=summaries)
        )
    except Exception as exc:
        _atomic_json(out / "run.json", dict(meta, status="failed", error=str(exc)))
        raise
    tied = sum(r["root_optima"] > 1 for r in summaries.values())
    print(
        f"[tree-root] {len(summaries)} rooted, {len(trees)-len(summaries)} held; {tied} families have tied roots. See run.json.",
        file=sys.stderr,
    )
    return out
