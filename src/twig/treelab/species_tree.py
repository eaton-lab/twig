"""Estimate species trees from the verified Twig gene-tree and taxon ledgers."""

import csv
import hashlib
import json
import math
import shutil
import subprocess
import sys
from argparse import Namespace
from pathlib import Path

import toytree

from twig.treelab.tree_root import _inferred_ledgers
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file


def _load(src):
    pins = {
        name: digest_file(src / name)
        for name in ("run.json", "trees.tsv", "copies.tsv")
    }
    if json.loads((src / "run.json").read_text())["status"] != "completed":
        raise TwigError("Supply a completed tree-infer project")
    trees, _, mapping = _inferred_ledgers(src / "trees.tsv", src / "copies.tsv")
    for row in trees.values():
        g = row["orthogroup"]
        tips = mapping[g]
        if row["status"] == "held" and not row["tree"] and not tips:
            yield g, None, tips, ""
            continue
        path = (src / row["tree"]).resolve()
        if (
            row["status"] != "completed"
            or not path.is_relative_to(src)
            or not path.is_file()
        ):
            raise TwigError(f"{g}: invalid inferred tree")
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != row["tree_sha256"]:
            raise TwigError(f"{g}: tree checksum mismatch")
        tree = toytree.tree(data.decode(), internal_labels="name")
        if (
            tree.ntips != len(tips)
            or tree.ntips != int(row["tips"])
            or set(tree.get_tip_labels()) != tips.keys()
            or any(not t or any(c.isspace() for c in t) for t in tips.values())
        ):
            raise TwigError(f"{g}: inconsistent tree tips or taxon assignments")
        yield g, tree, tips, row["tree_sha256"]
    if any(digest_file(src / name) != sha for name, sha in pins.items()):
        raise TwigError("Inference ledger changed while preparing inputs")


def run_species_tree(args: Namespace) -> Path:
    """Fit species trees to copy-aware subsets of verified gene trees.

    Args
    ----
    args : Namespace
        Input tree-infer project, new output directory, method, coverage,
        executable paths, optional outgroup taxon and thread count.

    Returns
    -------
    Path
        Directory containing the family selections, mappings, logs and trees.

    Raises
    ------
    TwigError
        If inputs are inconsistent, a requested fit fails, or no family qualifies.
    OSError
        If the project or output files cannot be accessed.
    """
    src, out = args.input.resolve(), args.output.resolve()
    if args.min_taxa < 4 or args.threads < 1:
        raise TwigError(
            "--min-taxa must be at least four and --threads must be positive"
        )
    if out.exists():
        raise TwigError(f"Choose a new output directory: {out}")
    methods = ("astral", "astral-pro") if args.method == "both" else (args.method,)
    out.mkdir(parents=True)
    report = dict(
        input=str(src),
        threads=args.threads,
        min_taxa=args.min_taxa,
        outgroup=args.outgroup,
        methods={},
    )
    receipt = out / "run.json"
    _atomic_json(receipt, dict(report, status="running"))
    try:
        print(
            f"[species-tree] Checking tree checksums and taxon assignments in {src}.",
            file=sys.stderr,
        )
        families = list(_load(src))
        with (out / "families.tsv").open("x") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(["orthogroup", "tips", "taxa", "tree_sha256", *methods])
            selected = {m: [] for m in methods}
            for g, tree, mapping, sha in families:
                n = len(set(mapping.values()))
                states = []
                for m in methods:
                    reason = "included"
                    if tree is None:
                        reason = "held"
                    elif n < args.min_taxa:
                        reason = "below_min_taxa"
                    elif m == "astral" and n < len(mapping):
                        reason = "multicopy"
                    else:
                        selected[m].append((g, tree, mapping))
                    states.append(reason)
                writer.writerow([g, len(mapping), n, sha, *states])
        for m, group in selected.items():
            fit = report["methods"][m] = dict(families=len(group))
            if not group:
                fit["status"] = "no_eligible_families"
                print(
                    f"[species-tree] {m}: skipped; no eligible families.",
                    file=sys.stderr,
                )
                continue
            binary = shutil.which(args.astral if m == "astral" else args.astral_pro)
            if not binary:
                raise TwigError(f"Missing {m} executable; see --{m}")
            work = out / m
            work.mkdir()
            taxa = set()
            with (work / "input.nwk").open("x") as trees, (work / "mapping.tsv").open(
                "x"
            ) as mapping_file, (work / "tips.tsv").open("x") as ids:
                writer = csv.writer(ids, delimiter="\t", lineterminator="\n")
                writer.writerow(["alias", "orthogroup", "protein_id", "taxon"])
                for i, (g, original, mapping) in enumerate(group):
                    # Unique aliases keep punctuation and repeated protein names out of ASTER.
                    tree = original.copy()
                    for j, node in enumerate(tree[: tree.ntips]):
                        name = node.name
                        taxon = mapping[name]
                        taxa.add(taxon)
                        node.name = f"F{i}T{j}"
                        writer.writerow([node.name, g, name, taxon])
                        mapping_file.write(f"{node.name}\t{taxon}\n")
                    trees.write(tree.write(internal_labels=None) + "\n")
            if args.outgroup and args.outgroup not in taxa:
                raise TwigError(f"{m}: outgroup {args.outgroup} is absent")
            cmd = [
                str(Path(binary).resolve()),
                "-i",
                "input.nwk",
                "-a",
                "mapping.tsv",
                "-o",
                "native.nwk",
                "-t",
                str(args.threads),
            ]
            fit.update(
                taxa=len(taxa), command=cmd, binary_sha256=digest_file(Path(binary))
            )
            print(
                f"[species-tree] {m}: fitting {len(group)}/{len(families)} families across {len(taxa)} taxa.",
                file=sys.stderr,
            )
            with (work / "execution.log").open("x") as log:
                status = subprocess.run(
                    cmd, cwd=work, stdout=log, stderr=subprocess.STDOUT
                ).returncode
            if status or not (work / "native.nwk").is_file():
                raise TwigError(f"{m} failed; see {work/'execution.log'}")
            tree = toytree.tree(work / "native.nwk")
            if tree.ntips != len(taxa) or set(tree.get_tip_labels()) != taxa:
                raise TwigError(f"{m}: output taxa disagree with inputs")
            # CASTLES can return NaN lengths on tiny inputs. Preserve the native
            # estimates; orient the topology with neutral lengths and omit them
            # entirely from the published Newick rather than inventing distances.
            lengths_ok = all(
                math.isfinite(n.dist) and n.dist >= 0 for n in tree if not n.is_root()
            )
            fit["branch_lengths"] = (
                "native" if lengths_ok else "omitted_invalid_estimates"
            )
            if not lengths_ok:
                print(
                    f"[species-tree] {m}: undefined branch lengths; publishing topology and support only.",
                    file=sys.stderr,
                )
                for node in tree:
                    node._dist = 1.0
            tree = tree.root(args.outgroup) if args.outgroup else tree.unroot()
            target = work / "species.nwk"
            tree.write(target, **({} if lengths_ok else {"dist_formatter": None}))
            fit.update(status="completed", sha256=digest_file(target))
            print(f"[species-tree] {m}: verified {target}", file=sys.stderr)
        if not any(selected.values()):
            raise TwigError("No eligible families; see families.tsv")
    except Exception as exc:
        _atomic_json(receipt, dict(report, status="failed", error=str(exc)))
        raise
    _atomic_json(receipt, dict(report, status="completed"))
    return out
