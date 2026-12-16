"""Conservative local masking of RNA-disputed transcript copy switches."""

_MAX_CODONS = 12
_MIN_RETAINED = 0.90
_MIN_STARTS = 3


def _mask_policy():
    return dict(
        max_codons=_MAX_CODONS,
        min_callable_fraction_retained=_MIN_RETAINED,
        min_spanning_starts=_MIN_STARTS,
        assigned_markers_per_flank=2,
        spanning_path="unique_haplotype_exact_flanks_and_diagnostics",
    )


def _unique_offset(seq, word):
    start = seq.find(word)
    return start if start >= 0 and seq.find(word, start + 1) < 0 else None


def _candidate(seq, diagnostics, own, block):
    """Bound one foreign tract with two assigned markers on each side.

    All offsets are zero-based here. Keep the full anchoring word to locate
    the same bases after trimming and any family realignment.
    """
    foreign = [
        j for j, (i, bases) in enumerate(diagnostics) if seq[i] == bases[1 - own]
    ]
    if len(foreign) < 2:
        return dict(status="unbounded")
    a, b = foreign[0], foreign[-1]
    if b - a + 1 != len(foreign):
        return dict(status="multiple_or_mixed_tracts")
    if a < 2 or b + 2 >= len(diagnostics):
        return dict(status="unbounded")
    anchors = diagnostics[a - 2 : a] + diagnostics[b + 1 : b + 3]
    if any(seq[i] != bases[own] for i, bases in anchors):
        return dict(status="ambiguous_flanks")
    core = diagnostics[a : b + 1]
    lo, hi = core[0][0], core[-1][0]
    if lo + 1 < block["start"] or hi + 1 > block["end"]:
        return dict(status="outside_switch_block")
    if hi // 3 - lo // 3 + 1 > _MAX_CODONS:
        return dict(status="too_wide")
    start, end = anchors[0][0], anchors[-1][0] + 1
    original = seq[start:end]
    if set(original) - set("ACGT") or _unique_offset(seq, original) != start:
        return dict(status="ambiguous_cds")
    # The assigned path is a read test only. Never impute these alleles
    # into the study sequence, even when both libraries agree.
    expected = list(original)
    for i, bases in core:
        expected[i - start] = bases[own]
    return dict(
        status="bounded",
        start=start,
        original=original,
        expected="".join(expected).encode(),
        path=("LL", "RR")[own],
        sites=[i + 1 for i, _ in core],
        anchors=[i + 1 for i, _ in anchors],
    )


def _span(mask, mapped, phred):
    """Return the observed core only for a continuous, consistent fragment.

    Non-diagnostic bases between the first and last disputed sites will be
    hidden. Require an observed haplotype there, not an imputed consensus.
    """
    word = mask["expected"]
    start = mask["start"]
    lo = mask["sites"][0] - 1 - start
    hi = mask["sites"][-1] - start
    for _, offset, seq, qual in mapped:
        i = start - offset
        read = seq[i : i + len(word)]
        if (
            i < 0
            or len(read) != len(word)
            or min(qual[i : i + len(word)]) < 33 + phred
            or read[:lo] != word[:lo]
            or read[hi:] != word[hi:]
            or read[lo:hi].strip(b"ACGT")
            or any(read[j - start - 1] != word[j - start - 1] for j in mask["sites"])
        ):
            continue
        # One mate must bridge the entire interval. The other mate can
        # veto a conflicting high-quality call anywhere in the overlap.
        for _, x, s, q in mapped:
            if any(
                q[j - x] >= 33 + phred
                and s[j - x] != 78
                and s[j - x] != read[j - start]
                for j in range(max(x, start), min(x + len(s), start + len(word)))
            ):
                return None
        return read[lo:hi].decode()
    return None


def _select_mask(row, mask, controls):
    """Only a retained artifact lacking a unique replacement needs a mask."""
    if row.get("replacement"):
        return "replacement_preferred"
    if row["action"] == "hold":
        return "already_held"
    if mask["status"] != "bounded":
        return mask["status"]
    row["mask_sites"] = mask["sites"]
    row["mask_anchors"] = mask["anchors"]
    # Several partial matches, pooled tissues or conflicting paths must
    # never manufacture three independent starts for one haplotype.
    supported = {}
    for obs in controls:
        for hap, n in obs["mask_haplotypes"].items():
            if n >= _MIN_STARTS:
                supported.setdefault(hap, {})[obs["library"]] = n
    if not supported:
        return "insufficient_spans"
    if len(supported) > 1:
        return "conflicting_spans"
    hap, row["mask_support"] = next(iter(supported.items()))
    first = mask["sites"][0]
    i = first - 1 - mask["start"]
    row["mask_internal_differences"] = [
        first + j for j, c in enumerate(hap.encode()) if c != mask["expected"][i + j]
    ]
    row["_mask"] = mask
    return "supported"


def _project(seq, mask):
    """Return a masked row and one-based codon limits, or fail closed."""
    offset = _unique_offset(seq, mask["original"])
    if offset is None or (offset - mask["start"]) % 3 or len(seq) % 3:
        return None
    shift = offset - mask["start"]
    start = (mask["sites"][0] - 1 + shift) // 3
    end = (mask["sites"][-1] - 1 + shift) // 3 + 1
    bases = seq[3 * start : 3 * end]
    if set(bases) - set("ACGT") or end - start > _MAX_CODONS:
        return None
    callable_count = sum(
        not set(seq[i : i + 3]) - set("ACGT") for i in range(0, len(seq), 3)
    )
    if callable_count - (end - start) < callable_count * _MIN_RETAINED:
        return None
    masked = seq[: 3 * start] + "NNN" * (end - start) + seq[3 * end :]
    return masked, [start + 1, end]
