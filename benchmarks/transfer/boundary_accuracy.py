"""Evaluate local refinement against the simulated ancestral site of each codon.

The alignment code has no dependency on this module or its answer key.
"""

from collections import Counter
from itertools import combinations
from math import comb

from .score import _pairs as _pair_count


def _check(matrix, t, filtered):
    """Require exact positional maps to avoid ambiguity in repeated codons."""
    if (
        set(matrix) != set(t["sites"])
        or not matrix
        or len({len(s) for s in matrix.values()}) != 1
    ):
        raise ValueError("Expected one rectangular alignment of all simulated copies")
    for name, row in matrix.items():
        expected = iter(t["sites"][name])
        seen = [s for s in row if s is not None]
        if (filtered and any(s not in expected for s in seen)) or (
            not filtered and seen != t["sites"][name]
        ):
            raise ValueError(f"Changed site order or membership in {name}")


def _score(matrix):
    site = Counter(x for row in matrix.values() for x in row if x is not None)
    correct = predicted = mixed = 0
    for column in zip(*matrix.values(), strict=True):
        counts = Counter(x for x in column if x is not None)
        predicted += comb(counts.total(), 2)
        correct += _pair_count(counts)
        mixed += len(counts) > 1
    possible = _pair_count(site)
    return dict(
        available=possible,
        right=correct,
        wrong=predicted - correct,
        observed=site.total(),
        ambiguous=0,
        split=possible - correct,
        mixed=mixed,
        columns=len(next(iter(matrix.values()))),
    )


def _zones(t):
    """Mark insertion events and the four ancestral codons on each side."""
    length = t["root_size"]
    positions = [b for _, b, _, _ in t["events"]]
    return {
        s: (
            "insert"
            if s >= length
            else "near"
            if any(b - 3 <= s <= b + 4 for b in positions)
            else "ends"
            if s < 10 or s >= length - 10
            else "other"
        )
        for s in t["oracle_order"]
    }


def _event_ids(t):
    # Site numbers were assigned in simulation creation order, before the
    # ancestral alignment sorted insertions by position. Deleted sites still
    # consume IDs. A coincidence in breakpoint never implies common ancestry.
    events = [0] * t["root_size"]
    for idx, (_, _, marker, width) in enumerate(t["events"], 1):
        assert marker == idx
        events.extend([marker] * width)
    assert max(t["oracle_order"]) < len(events)
    return events


def _wrong(x, y, events):
    a, b = events[x], events[y]
    if a == b:
        return "insert_offset" if a else "ancestral_offset"
    return "independent" if a and b else "mixed"


def _columns(matrix, events, zone):
    for column in zip(*matrix.values(), strict=True):
        counts = Counter(x for x in column if x is not None)
        c = Counter()
        for s, n in counts.items():
            c["right_" + zone[s]] += n * (n - 1) // 2
            c["cells_" + zone[s]] += n
            c["wrong_ends_" + zone[s]] += n * (counts.total() - n)
        for (x, n), (y, m) in combinations(counts.items(), 2):
            c["bad_" + _wrong(x, y, events)] += n * m
        c["wrong"] = sum(k for key, k in c.items() if key.startswith("bad_"))
        c["right"] = sum(k for key, k in c.items() if key.startswith("right_"))
        c["dirty"] = int(c["wrong"] > 0)
        yield c


def _sum(cols):
    out = Counter()
    for c in cols:
        out.update(c)
    return out


def _rating(before, after, report, t):
    events = _event_ids(t)
    zone = _zones(t)
    all_cols = [list(_columns(m, events, zone)) for m in (before, after)]
    hist = Counter()
    cases = []
    # Count both newly recovered and broken true pairs, including cases
    # where a different alignment changes which sites trimAl removes.
    for item in report["intervals"]:
        lo, hi = item["start"] - 1, item["end"]
        if not item.get("realigned"):
            continue
        old = _sum(all_cols[0][lo:hi])
        new = _sum(all_cols[1][item["output_start"] - 1 : item["output_end"]])
        hist.update(old)
        cases.append(
            dict(
                start=lo + 1,
                end=hi,
                wrong_before=old["wrong"],
                wrong_after=new["wrong"],
                net_correct=new["right"] - old["right"],
                old_independent=old["bad_independent"],
                old_mixed=old["bad_mixed"],
                old_insert_offset=old["bad_insert_offset"],
                old_ancestral_offset=old["bad_ancestral_offset"],
            )
        )
    return dict(affected=hist, windows=cases)


def _pairs(matrix):
    # Stable identities let the comparison distinguish false pair removal
    # from trading one wrong partner for a different wrong partner.
    present = {}
    for col in zip(*(matrix[n] for n in sorted(matrix)), strict=True):
        for (a, x), (b, y) in combinations(
            [(i, x) for i, x in enumerate(col) if x is not None], 2
        ):
            present[a, x, b, y] = x == y
    return present


def _paired(a, b, events, zone):
    left, right = _pairs(a), _pairs(b)
    stats = Counter()
    for x, y, label in [(left, right, "lost"), (right, left, "gained")]:
        for key in x.keys() - y.keys():
            _, i, _, j = key
            if x[key]:
                stats[label + "_true_" + zone[i]] += 1
            else:
                stats[label + "_false_" + _wrong(i, j, events)] += 1
    return stats


def score_boundaries(raw, refined, original, final, report, truth):
    """Compare before and after realignment and the subsequent filtering step.

    Args
    ----
    raw, refined : dict
        Original and candidate unfiltered alignments keyed by simulated copy,
        with one source site ID per codon or None for a gap.
    original, final : dict
        Corresponding filtered maps. Obtain retained columns from trimAl's
        numbered output so repeated codons cannot silently change identity.
    report : dict
        Interval audit from align-refine with 1-based source and output spans.
    truth : dict
        Family ancestry from selection_panel, including any deleted sites in
        the insertion event numbering.

    Returns
    -------
    dict
        Pair counts by stage and region, gained and lost pairs, and errors
        in proposed intervals. Each incorrect pair contributes two endpoints.

    Raises
    ------
    ValueError
        If rows are missing, nonrectangular, reordered or duplicated.
    KeyError
        If the simulated genealogy or report lacks a required field.
    AssertionError
        If site numbering or independent pair totals disagree.
    """
    t = truth
    for data in (raw, refined):
        _check(data, t, False)
    for data in (original, final):
        _check(data, t, True)
    events = _event_ids(t)
    zone = _zones(t)
    result = _rating(raw, refined, report, t)
    for tag, mat in zip(
        ("baseline_raw", "trial_raw", "baseline_post", "trial_post"),
        [raw, refined, original, final],
        strict=True,
    ):
        stats = _sum(_columns(mat, events, zone))
        ref = _score(mat)
        assert stats["right"] == ref["right"] and stats["wrong"] == ref["wrong"]
        assert (
            sum(stats["wrong_ends_" + k] for k in ("near", "insert", "other", "ends"))
            == ref["wrong"] * 2
        )
        stats.update({k: v for k, v in ref.items() if k not in ["right", "wrong"]})
        result[tag] = stats
    for tag, a, b in (("raw", raw, refined), ("post", original, final)):
        result[tag + "_changes"] = _paired(a, b, events, zone)
    result["truth"] = hist = Counter()
    for site, n in Counter(s for row in t["sites"].values() for s in row).items():
        hist["potential_" + zone[site]] += n * (n - 1) // 2
    assert (
        sum(hist.values())
        == result["baseline_raw"]["available"]
        == result["trial_raw"]["available"]
    )
    return result
