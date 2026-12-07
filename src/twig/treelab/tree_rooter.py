#!/usr/bin/env python

"""Root gene trees using explicit outgroups or minimal ancestor deviation."""

import sys

from loguru import logger
import toytree
from twig.treelab.root_checks import _check_tip_map, _edges, _restore_support
from twig.utils.logger_setup import set_log_level


def get_rooting_clades(sptree, outgroups):
    """Return list of rooting clades traversing down sptree"""
    tips = sptree.get_tip_labels()
    ingroup = set(tips) - set(outgroups)

    # traverse tree from root to tips selecting smaller child clade
    root_clades = []
    for node in sptree:
        if node.children:
            children = sorted(node.children, key=lambda x: len(x.get_leaves()))
            root_clade = children[0].get_leaf_names()
            if not any(i in root_clade for i in ingroup):
                root_clades.append(root_clade)
    return root_clades[::-1]


def set_delim_labels(tree, delim, idxs, join):
    """Strip names to keep only accession IDs"""
    for node in tree[: tree.ntips]:
        items = node.name.split(delim)
        label = join.join([items[i] for i in idxs])
        node.delim = label
    return tree


def run_tree_rooter(args):
    """Root input trees and preserve support labels on their original edges.

    Args
    ----
    args : argparse.Namespace
        Input trees, outgroup labels or sample map, optional rooted species
        tree, label parsing rules, MAD fallback and output destination.

    Returns
    -------
    None
        Writes Newick trees and prints counts by rooting method.

    Raises
    ------
    TwigError
        If tip identity, topology or split support cannot be verified.
    OSError
        If inputs or the output cannot be accessed.
    """
    set_log_level(args.log_level)
    assert args.input.exists(), f"trees file {args.input} not found."

    # parse the imap
    imap = {}
    if args.imap:
        with args.imap.open() as hin:
            for line in hin.readlines():
                data = line.strip().split()
                if data:
                    if len(data) == 1:
                        label = pop = data[0]
                    else:
                        label = data[0]
                        pop = data[1]
                    imap[label] = pop
        outgroups = [i for (i, j) in imap.items() if j == "outgroup"]
    else:
        outgroups = args.outgroups
    assert outgroups or args.mad, "no outgroups specified with -r or -I"

    # get root_clades from sptree or outgroups
    outgroups = outgroups or []
    if args.sptree:
        sptree = toytree.tree(args.sptree, internal_labels="name")
        root_clades = get_rooting_clades(sptree, outgroups)
    else:
        root_clades = [i.split(",") for i in outgroups] if outgroups else []
    logger.debug(f"ordered rooting clades: {root_clades}")
    assert (
        root_clades or args.mad
    ), "no clades in sptree match to specified outgroups. Check delim args?"

    # track success
    count = {"rerooted": 0, "not-rerooted": 0}
    rtrees = []
    utrees = []

    # iterate over newicks in treefile
    with args.input.open() as datain:
        for nwk in datain:
            if not nwk.strip():
                continue
            tree = toytree.tree(nwk, internal_labels="name")
            tips, support = _edges(tree)
            tree = set_delim_labels(tree, args.delim, args.delim_idxs, args.delim_join)
            _check_tip_map(tips, {n.name: n.delim for n in tree[: tree.ntips]})
            rooted = False

            # iteratively attempt to root on each 'root_clade' option
            for rc in root_clades:
                try:
                    # get tipnodes in gtree that are in rootclade
                    onodes = [i for i in tree[: tree.ntips] if i.delim in rc]
                    if not onodes:
                        logger.debug(f"tree cannot be rooted on root clade {rc}")
                        continue
                    # try rooting the tree on a set of rootclade tips
                    _tree = tree.root(*onodes)

                    # validate that ingroup is monophyletic (i.e., there are not
                    # other outgroup samples nested in it).
                    inodes = [
                        i for i in _tree[: _tree.ntips] if i.delim not in outgroups
                    ]
                    if not inodes or not _tree.is_monophyletic(*inodes):
                        logger.debug(
                            "rooted tree does not contain monophlyetic ingroup"
                        )
                        continue

                    # success
                    tree = _tree
                    rooted = True
                    break

                # errors that arise on bad .root() options
                except (AttributeError, ValueError):
                    pass
                except toytree.utils.ToytreeError:
                    pass

            if not rooted and args.mad:
                tree = tree.mod.root_on_minimal_ancestor_deviation()
                count["mad-rooted"] = count.get("mad-rooted", 0) + 1
                rooted = True
            _restore_support(tree, tips, support)
            # Apply optional display labels only after verifying original copy identities.

            if args.relabel_delim:
                for node in tree[: tree.ntips]:
                    node.name = node.delim

            if rooted:
                count["rerooted"] += 1
                rtrees.append(tree)
            else:
                count["not-rerooted"] += 1
                utrees.append(tree)

    # print stats
    for key in count:
        print(f"'{key}': {count[key]}", file=sys.stderr)

    # select return set
    tset = utrees if args.not_rooted else rtrees
    if args.out:
        with open(args.out, "w") as hout:
            for tree in tset:
                hout.write(
                    tree.write(internal_labels="name", internal_labels_formatter=None)
                    + "\n"
                )
    else:
        for tree in tset:
            sys.stdout.write(
                tree.write(internal_labels="name", internal_labels_formatter=None)
                + "\n"
            )


def main():
    from twig.cli.subcommands import get_parser_tree_rooter

    parser = get_parser_tree_rooter()
    args = parser.parse_args()
    run_tree_rooter(args)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        logger.warning("interrupted by user")
    except Exception as exc:
        logger.error(exc)
        raise
