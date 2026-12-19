"""Project supported splits onto alternative representatives of the same samples."""

from collections import Counter, defaultdict
from itertools import combinations, islice, product
from math import prod

import toytree

from twig.treelab.root_checks import _edges
from twig.utils import TwigError


def _tree(source):
    return toytree.tree(source, internal_labels="name")


def _view(tree):
    return [
        dict(
            id=n.idx,
            label=n.name or "",
            length=n.dist,
            children=[c.idx for c in n.children],
        )
        for n in tree
    ]


def _preview(tree, members, root):
    if (
        not members
        or len(set(members)) != len(members)
        or set(members) - set(tree.get_tip_labels())
    ):
        raise TwigError("Choose distinct tips present in this tree")
    if root and root not in members:
        raise TwigError("The outgroup must be a member of the preview")
    if len(members) == 1:
        return [dict(id=0, label=members[0], length=0, children=[])]
    pruned = tree.mod.prune(*members, preserve_dists=True)
    if pruned.ntips > 2:
        pruned = pruned.unroot()
        if root:
            pruned = pruned.root(root)
    # A projected edge may combine several original edges. Only the original view
    # displays their SH-aLRT / UFBoot labels.
    for n in pruned:
        if not n.is_leaf():
            n.name = ""
    return _view(pruned)


def _edge_masks(tree, bits):
    if set(tree.get_tip_labels()) != bits.keys() or len(bits) != tree.ntips:
        raise TwigError("Tree tips disagree with the copy or bootstrap map")
    masks = {}
    for node in tree:
        masks[node.idx] = (
            bits[node.name]
            if node.is_leaf()
            else sum(masks[c.idx] for c in node.children)
        )
    return tuple(masks[n.idx] for n in tree if not n.is_leaf() and not n.is_root())


def _project(edges, keep):
    found = set()
    for edge in edges:
        left = keep & edge
        right = keep ^ left
        if left.bit_count() > 1 and right.bit_count() > 1:
            found.add(min(left, right))
    return found


def _conflicts(left, right, universe):
    return all(
        (
            left & right,
            left & (universe ^ right),
            (universe ^ left) & right,
            universe ^ (left | right),
        )
    )


def _lineages(gene, roster, threshold=95):
    """Choose a reproducible candidate duplication edge solely from the gene tree."""
    tips, edges = _edges(gene)
    candidates = []
    for split, label in edges.items():
        try:
            uf = float(label.split("/")[-1])
        except ValueError:
            continue
        side, other = set(split), tips - set(split)
        samples = {roster[p] for p in side}
        peers = {roster[p] for p in other}
        shared = len(samples & peers)
        if uf >= threshold and shared >= 2 and min(len(samples), len(peers)) >= 4:
            candidates.append(((shared, min(len(side), len(other)), uf), split))
    if not candidates:
        return [sorted(tips)]
    side = set(max(candidates)[1])
    return [sorted(side), sorted(tips - side)]


def _screen(gene, species, roster, bootstrap, aliases, threshold):
    """Count replicate splits once per projection and compare matched single substitutions."""
    tips = sorted(gene.get_tip_labels())
    bits = {p: 1 << i for i, p in enumerate(tips)}
    edges = _edge_masks(gene, bits)
    if set(aliases.values()) != set(tips) or len(aliases) != len(tips):
        raise TwigError("Bootstrap aliases differ from original tips")
    rep_bits = {a: bits[p] for a, p in aliases.items()}
    with bootstrap.open() as stream:
        reps = [
            _edge_masks(_tree(line.strip()), rep_bits)
            for line in stream
            if line.strip()
        ]
    if not reps:
        raise TwigError("Bootstrap file is empty")
    stips = species.get_tip_labels()
    sbits = {s: 1 << i for i, s in enumerate(stips)}
    sedges = _edge_masks(species, sbits)
    results, flags = [], set()
    for members in _lineages(gene, roster):
        options = defaultdict(list)
        for pid in members:
            if roster[pid] in sbits:
                options[roster[pid]].append(pid)
        samples = sorted(options)
        total = prod(len(v) for v in options.values())
        trials = []
        results.append(
            dict(
                members=members,
                samples=samples,
                total=total,
                trials=trials,
                incomplete=total > 64,
                outside_species_tree=[p for p in members if roster[p] not in sbits],
            )
        )
        if len(samples) < 4 or total < 2:
            continue
        universe = sum(sbits[s] for s in samples)
        expected = _project(sedges, universe)
        for picked in islice(product(*(options[s] for s in samples)), 64):
            keep = sum(bits[p] for p in picked)
            freq = Counter()
            for replicate in reps:
                freq.update(_project(replicate, keep))
            obs = {}
            for split in _project(edges, keep):
                mask = sum(sbits[roster[p]] for p in picked if bits[p] & split)
                obs[min(mask, universe ^ mask)] = 100 * freq[split] / len(reps)
            trials.append(
                dict(
                    picks=list(picked),
                    matches=len(expected & obs.keys()),
                    possible=len(expected),
                    observed=sorted(obs),
                    conflicts={
                        s: v
                        for s, v in obs.items()
                        if any(_conflicts(s, t, universe) for t in expected)
                    },
                )
            )
        for first, second in combinations(trials, 2):
            changed = [
                (a, b) for a, b in zip(first["picks"], second["picks"]) if a != b
            ]
            if len(changed) != 1:
                continue
            for test, control, pid in (
                (first, second, changed[0][0]),
                (second, first, changed[0][1]),
            ):
                if any(
                    s not in control["observed"] and v >= threshold
                    for s, v in test["conflicts"].items()
                ):
                    flags.add(pid)
        # Publish split labels in assembly coordinates, independent of input tip numbering.
        for trial in trials:
            del trial["observed"]
            trial["conflicts"] = [
                dict(side=[s for s in samples if sbits[s] & mask], ufboot=value)
                for mask, value in trial["conflicts"].items()
            ]
    return dict(
        status="assessed",
        threshold=threshold,
        replicates=len(reps),
        flags=sorted(flags),
        lineages=results,
    )
