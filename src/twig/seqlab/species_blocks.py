"""Soft species context for computational subdivisions of a protein guide."""

from pathlib import Path

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _species_context(path, samples):
    """Represent unrooted species splits as masks, ignoring lengths and tip order."""
    import toytree

    path = Path(path).resolve()
    pin = digest_file(path)
    try:
        tree = toytree.tree(path.read_text().strip())
    except Exception as exc:
        raise TwigError(f"Cannot parse species tree {path}: {exc}") from exc
    tips = tree.get_tip_labels()
    if len(tips) < 4 or len(set(tips)) != len(tips) or not all(tips):
        raise TwigError("Supply a species tree with at least four unique named tips")
    bits = {t: 1 << i for i, t in enumerate(sorted(tips))}
    known = set(samples.values()) & bits.keys()
    if samples and not known:
        raise TwigError("No species-tree tips match the sample labels")
    # The species tree never determines a protein's assignment. It scores only
    # existing protein-guide cuts, with one vote per sample per side.
    edges = [
        (sum(bits[t] for t in a), sum(bits[t] for t in b))
        for a, b in tree.iter_bipartitions()
    ]
    return dict(
        bits=bits,
        edges=edges,
        samples=samples,
        report=dict(
            path=str(path),
            sha256=pin,
            matched_samples=sorted(known),
            unmapped_samples=sorted(set(samples.values()) - known),
            cuts=[],
            weight=0.2,
            method="shared_unrooted_splits_v1",
        ),
    )


def _landmark_masks(context, names, matrix, overlaps):
    """Avoid rewarding a split based on weak or ambiguous nearest landmarks."""
    masks = [0] * matrix.shape[1]
    for i, n in enumerate(names):
        best = int(matrix[i].argmin())
        dist = matrix[i, best]
        if overlaps[i, best] < 3 or dist > 0.95 or sorted(matrix[i])[1] - dist < 0.02:
            continue
        masks[best] |= context["bits"].get(context["samples"][n], 0)
    return masks


def _choose_cut(group, cuts, weights, context, masks):
    """Prefer recurrence across species branches within a bounded balance penalty."""
    total = int(sum(weights[i] for i in group))

    def balance(cut):
        return abs(total - 2 * int(sum(weights[i] for i in cut)))

    original = min(cuts, key=lambda c: (balance(c), sorted(c)))
    if not context:
        return original

    def mask(side):
        result = 0
        for i in side:
            result |= masks[i]
        return result

    # Project each branch onto the current group's represented samples. Suppress
    # redundant splits after projection, including those caused by missing tips.
    seen = mask(group)
    edges = set()
    for a, b in context["edges"]:
        x, y = a & seen, b & seen
        if min(x.bit_count(), y.bit_count()) >= 2:
            edges.add((min(x, y), max(x, y)))

    def evaluate(cut):
        left, right = mask(cut), mask(group - cut)
        # Both proposed blocks must independently span the same internal
        # split with at least two distinct samples on each side in each block.
        repeated = sum(
            min((side & half).bit_count() for side in (left, right) for half in edge)
            >= 2
            for edge in edges
        )
        return dict(
            landmarks=sorted(cut),
            imbalance=balance(cut) / total,
            repeated_splits=repeated,
            shared_samples=(left & right).bit_count(),
        )

    report = context["report"]
    stats = {c: evaluate(c) for c in cuts}

    def score(cut):
        row = stats[cut]
        return (
            row["imbalance"]
            - report["weight"] * row["repeated_splits"] / max(1, len(edges)),
            balance(cut),
            sorted(cut),
        )

    chosen = min(cuts, key=score)
    report["cuts"].append(
        dict(
            group=sorted(group),
            copies=total,
            possible_splits=len(edges),
            sequence_only=stats[original],
            selected=stats[chosen],
            changed=original != chosen,
        )
    )
    return chosen
