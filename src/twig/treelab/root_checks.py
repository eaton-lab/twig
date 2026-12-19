"""Shared undirected edge identities and copy checks for rooting methods."""

from twig.utils import TwigError


def _side(side, universe):
    halves = (tuple(sorted(side)), tuple(sorted(universe.difference(side))))
    return min(halves, key=lambda x: (len(x), x))


def _edges(tree):
    """Associate support strings with undirected splits across root changes."""
    tips = set(tree.get_tip_labels())
    if len(tips) != tree.ntips or "" in tips:
        raise TwigError("Gene-tree tip names must be unique and nonempty")
    edges = {}
    for node in tree:
        if node.is_root():
            continue
        split = _side(node.get_leaf_names(), tips)
        label = node.name if len(split) > 1 else ""
        if label and edges.get(split) and edges[split] != label:
            raise TwigError("Conflicting support on the two sides of a root edge")
        edges[split] = label or edges.get(split, "")
    return tips, edges


def _check_tip_map(tips, mapping):
    if tips != set(mapping) or any(not t for t in mapping.values()):
        raise TwigError("Missing or inconsistent per-copy assembly mapping")


def _restore_support(rooted, tips, support):
    # IQ-TREE stores paired SH/UFBoot values as internal *names*. Explicitly
    # reattach them to the same undirected edge after its direction changes.
    used = set()
    for node in rooted:
        if node.is_leaf():
            continue
        split = _side(node.get_leaf_names(), tips)
        node.name = support.get(split, "") if split not in used else ""
        used.add(split)
    if _edges(rooted) != (tips, support):
        raise TwigError("Rerooting changed a tip, split, or support label")
