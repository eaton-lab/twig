"""Descriptive, alignment-only evidence available for a branch-set comparison."""

from collections import Counter
from twig.locus.annotation import _TABLE


def _information(rows, foreground):
    """Measure observable variation without treating it as a power estimate."""
    if not foreground or not foreground < set(rows):
        raise ValueError("Need foreground and reference tips")
    size = len(next(iter(rows.values())))
    if size % 3 or any(len(s) != size for s in rows.values()):
        raise ValueError("Expected a rectangular codon alignment")
    info = dict(
        tips=len(rows),
        test_tips=len(foreground),
        reference_tips=len(rows) - len(foreground),
        codons=size // 3,
        shared_codons=0,
        replicated_codons=0,
        informative_nt=0,
    )
    for key in ("test", "reference"):
        info[key + "_callable"] = info[key + "_synonymous_columns"] = 0
    for j in range(0, size, 3):
        parts = {"test": [], "reference": []}
        for name, row in rows.items():
            c = row[j : j + 3]
            if c in _TABLE and _TABLE[c] != "*":
                parts["test" if name in foreground else "reference"].append(c)
        depth = min(map(len, parts.values()))
        info["shared_codons"] += int(depth > 0)
        info["replicated_codons"] += int(depth >= 2)
        for key, calls in parts.items():
            info[key + "_callable"] += len(calls)
            # Distinct synonymous codons in a column can mark variation.
            # These are observations, not independent substitutions or dS.
            info[key + "_synonymous_columns"] += int(
                len(set(calls)) > len({_TABLE[c] for c in calls})
            )
        for col in zip(*(parts["test"] + parts["reference"])):
            info["informative_nt"] += int(
                sum(k >= 2 for k in Counter(col).values()) >= 2
            )
    return info
