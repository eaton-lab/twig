"""Dated histories with explicit transfer, duplication and pruning of lost copies."""

from dataclasses import dataclass, field, replace
from itertools import count

SAMPLES = tuple(f"{clade}{i}" for clade in "RSDO" for i in range(1, 5))
SCENARIOS = (
    "vertical",
    "accelerated",
    "sister_duplicate",
    "hidden_paralogy",
    "expansion",
    "terminal",
    "ancestral",
    "ancestral_loss",
    "replacement",
    "ghost",
    "expansion_transfer",
)
TRANSFER = frozenset(SCENARIOS[5:])


@dataclass
class _Node:
    age: float
    branch: str
    locus: str
    event: str = "speciation"
    children: list = field(default_factory=list)
    rate: float = 1.0

    def _newick(self, labels, parent=None):
        if self.children:
            body = (
                "("
                + ",".join(child._newick(labels, self.age) for child in self.children)
                + ")"
            )
        else:
            body = labels[self.branch, self.locus]
        if parent is None:
            return body + ";"
        return f"{body}:{parent-self.age:.6f}"


def _species(locus="A"):
    def clade(k):
        pairs = []
        for a, b in ("12", "34"):
            tips = [_Node(0, k + i, locus, "tip") for i in (a, b)]
            pairs.append(_Node(0.12, k + a + b, locus, children=tips))
        return _Node(0.29, k, locus, children=pairs)

    return _Node(
        1,
        "root",
        locus,
        children=[
            _Node(0.53, k, locus, children=[clade(c) for c in k]) for k in ("RS", "DO")
        ],
    )


def _history(scenario, rng):
    """Place contemporaneous events on a fixed tree, then suppress unary nodes."""
    if scenario not in SCENARIOS:
        raise ValueError(scenario)
    # Rotate focal pairs to avoid confounding every event with assembly R1.
    ri, di = (rng.choice(("12", "21", "34", "43")) for _ in range(2))
    r, s = "R" + ri[0], "R" + ri[1]
    d = "D" + di[0]
    stem = scenario in ("ancestral", "ancestral_loss")
    donor = "D" + "".join(sorted(di)) if stem else d
    recipient = "R" + "".join(sorted(ri)) if stem else r
    events = []
    losses = set()
    copies = (
        8
        if scenario.startswith("expansion")
        else 2
        if scenario == "hidden_paralogy"
        else 1
    )
    if scenario == "hidden_paralogy":
        # An old duplicate retained in just two distant lineages can look
        # like transfer. There is no reticulation in this history.
        losses.update((t, "B") for t in SAMPLES if t not in {d, r})
        losses.add((d, "A"))
    if scenario == "replacement":
        losses.add((r, "A"))
    if scenario == "ancestral_loss":
        losses.add((s, "X"))
    if copies == 8:
        for locus in "BCDEFGH":
            losses.update((t, locus) for t in rng.sample(SAMPLES, rng.randrange(0, 4)))
    for assembly, locus in sorted(losses):
        events.append(dict(event="loss", branch=assembly, locus=locus, age=0.02))
    age = 0.2 if stem else 0.06

    def prune(node):
        key = (node.branch, node.locus)
        if key in losses:
            return None
        if node.children:
            children = [x for c in node.children if (x := prune(c)) is not None]
            if len(children) < 2:
                return children[0] if children else None
            node = replace(node, children=children)
        if key == (r, "A") and scenario == "accelerated":
            node.rate = 6
        if key == (r, "A") and scenario == "sister_duplicate":
            events.append(dict(event="duplication", branch=r, locus="B", age=0.07))
            return _Node(
                0.07, r, "A", "duplication", [node, replace(node, locus="B", rate=2)]
            )
        if key == (donor, "A") and scenario in TRANSFER:
            acquired = _Node(0, r, "X", "tip")
            if stem and (s, "X") not in losses:
                acquired = _Node(
                    0.12, recipient, "X", children=[acquired, _Node(0, s, "X", "tip")]
                )
            ghost = scenario == "ghost"
            events.append(
                dict(
                    event="transfer",
                    branch=recipient,
                    locus="X",
                    age=age,
                    donor="unsampled" if ghost else donor,
                    sampled_proxy=d,
                )
            )
            if ghost:
                # The unsampled donor diverges before transfer. The terminal
                # donor continuation has no observations in the sample.
                events.append(
                    dict(event="unsampled_split", branch=d, locus="A", age=0.105)
                )
                return _Node(
                    0.105,
                    d,
                    "A",
                    children=[
                        node,
                        _Node(age, "unsampled", "A", "transfer", [acquired]),
                    ],
                )
            return _Node(age, donor, "A", "transfer", [node, acquired])
        return node

    tree = prune(_species())
    for i in range(1, copies):
        locus = chr(65 + i)
        time = 1.06 + 0.045 * i if copies == 8 else 1.45
        events.append(dict(event="duplication", branch="root", locus=locus, age=time))
        tree = _Node(time, "root", "A", "duplication", [tree, prune(_species(locus))])
    return tree, events, dict(focal=r, sister=s, donor=d, recipient=recipient)


def _edges(root):
    """Store the complete sampled event history, including unary ghost donors."""
    numbers = count()

    def visit(node, parent):
        i = next(numbers)
        yield dict(
            index=i,
            parent=parent,
            branch=node.branch,
            locus=node.locus,
            age=node.age,
            event=node.event,
            rate=node.rate,
        )
        for child in node.children:
            yield from visit(child, i)

    yield from visit(root, None)
