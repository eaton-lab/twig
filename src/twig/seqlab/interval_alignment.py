"""Small, HSP-anchored peptide comparisons for disputed internal coding intervals."""

from functools import lru_cache


@lru_cache(maxsize=256)
def _paired(query, subject):
    """Global traceback in bounded windows, with a stable preference for aligned pairs."""
    # Seeded windows fix the flanks. Allow indels inside the window, including an
    # interval absent from the subject; matching an unknown residue gives no support.
    width = len(subject) + 1
    ptr = bytearray((len(query) + 1) * width)
    prev = [-3 * j for j in range(width)]
    for i, a in enumerate(query, 1):
        curr = [-3 * i]
        for j, b in enumerate(subject, 1):
            diag = prev[j - 1] + (2 if a == b and a not in "X*" else -1)
            choices = (diag, prev[j] - 3, curr[-1] - 3)
            score = max(choices)
            ptr[i * width + j] = choices.index(score)
            curr.append(score)
        prev = curr
    i, j = len(query), len(subject)
    result = [None] * i
    while i and j:
        op = ptr[i * width + j]
        if op == 0:
            result[i - 1] = subject[j - 1]
        i -= op != 2
        j -= op != 1
    return result


def _local_evidence(protein, interval, peers, own, proteins):
    """Use two flanking positions from a single frame-zero HSP to bound each comparison."""
    a, b = interval
    if a % 3 or b % 3 or not 4 <= (b - a) // 3 <= 120:
        return []
    a, b = a // 3, b // 3
    lo, hi = a - 8, b + 8
    if lo < 0 or hi > len(protein):
        return []
    candidates = []
    for t, subjects in peers.items():
        if t == own:
            continue
        for (frame, name), hsps in subjects.items():
            if frame or (t, name) not in proteins:
                continue
            for score, blocks in hsps:
                left = next(
                    (s + lo - q for q, end, s, _ in blocks if q <= lo and end >= a),
                    None,
                )
                right = next(
                    (s + hi - q for q, end, s, _ in blocks if q <= b and end >= hi),
                    None,
                )
                if left is not None and right is not None and 16 <= right - left <= 160:
                    candidates.append((-score, t, name, left, right))
    seen, rows = set(), []
    for _, t, name, left, right in sorted(candidates):
        if t in seen:
            continue
        seen.add(t)
        q = protein[lo:hi]
        mapped = _paired(q, proteins[t, name][left:right])
        identity = [u == v and u not in "X*" for u, v in zip(q, mapped)]
        pos = mapped[8:-8]
        hits = sum(identity[8:-8])
        pairs = sum(
            v is not None and v not in "X*" and u not in "X*"
            for u, v in zip(q[8:-8], pos)
        )
        agrees = (
            sum(identity[:8]) >= 6
            and sum(identity[-8:]) >= 6
            and pairs >= 0.7 * len(pos)
            and hits >= max(4, 0.5 * pairs)
        )
        rows.append(
            dict(
                assembly=t,
                subject=name,
                subject_aa=[left, right],
                query_aa=[lo, hi],
                left_identical=sum(identity[:8]),
                right_identical=sum(identity[-8:]),
                interval_paired=pairs,
                interval_identical=hits,
                supports_interval=agrees,
            )
        )
        if len(rows) == 3:
            break
    return rows


def _reviewed_mask(report, protein, peers, own, proteins):
    """Intersect earlier masks with supported internal proposals on original codon boundaries."""
    old = report["original_masked"] = report["masked"]
    result = []
    for d in report["fragment_review"]:
        if d["kind"] != "internal":
            continue
        if d["decision"] == "uncertain":
            d["local_comparisons"] = _local_evidence(
                protein, d["interval"], peers, own, proteins
            )
            if d["reason"] in {
                "partial_or_competing_match",
                "insufficient_independent_flanks_or_complete_ends",
            } and any(r["supports_interval"] for r in d["local_comparisons"]):
                d["original_reason"] = d["reason"]
                d.update(decision="keep", reason="anchored_local_peptide_alignment")
        if d["decision"] != "trim_candidate":
            continue
        a, b = d["proposed_mask"]
        for left, right in old:
            start = ((max(a, left) + 2) // 3) * 3
            end = (min(b, right) // 3) * 3
            if end > start:
                result.append((start, end))
                d["applied"] = True
    if sum(b - a for a, b in old) > sum(b - a for a, b in result):
        report["flags"].append("protected_disputed_fragment")
    report["masked"] = result


def _short_masks(report, seq, traces, own, quorum, *, native):
    """Require concordant, intact flanks before removing a stop-bearing fragment."""
    for item in report["fragment_review"]:
        if item["applied"]:
            continue
        inner = item["kind"] == "internal"
        if inner:
            if item["reason"] != "stop_inside_disputed_interval":
                continue
            a, b = item["interval"]
        elif item["decision"] == "trim_candidate" and item["reason"] in {
            "start_after_upstream_stop",
            "stop_at_supported_end",
        }:
            a, b = item["proposed_mask"]
        else:
            continue
        # An intact private exon or weakly aligned end alone is never sufficient.
        if not 24 <= b - a <= 120 or a % 3 or b % 3:
            continue
        check = item["short_review"] = {"interval": [a, b]}
        if (
            native
            or item["supported_hits"]
            or item["alternate_frame_hits"]
            or any(
                row["supports_interval"] for row in item.get("local_comparisons", [])
            )
        ):
            check["reason"] = "native_or_competing_evidence"
            continue
        if len(seq) % 3 or set(seq[a:b]) - set("ACGT"):
            check["reason"] = "partial_or_ambiguous"
            continue
        # Require the same HSP to span the proposed junction. Opposing weak
        # matches can leak a residue or two at either boundary, never centrally.
        required = {
            (t, n)
            for t, n, frame, kind in item["concordant_hits"]
            if not frame and kind == "family"
        }
        voters = set()
        conflict = False
        for assembly, name, ref, _, trace in traces:
            if assembly == own:
                continue
            paired, _ = trace.counts(a, b)
            if paired and (
                ref or trace.frame or paired > 2 or trace.counts(a + 6, b - 6)[0]
            ):
                conflict = True
                break
            if ref or trace.frame or (assembly, name) not in required or paired:
                continue
            if inner and (a, b) not in trace.skipped:
                continue
            flanks = ([(a - 30, a)] if a else []) + (
                [(b, b + 30)] if b < len(seq) else []
            )
            if all(
                0 <= lo < hi <= len(seq) and trace.counts(lo, hi)[1] >= 7
                for lo, hi in flanks
            ):
                voters.add(assembly)
        check["samples"] = sorted(voters)
        if conflict or len(voters) < max(3, quorum):
            check["reason"] = (
                "competing_match" if conflict else "insufficient_strong_flanks"
            )
            continue
        if any(a < y and x < b for x, y in report["masked"]):
            check["reason"] = "overlapping_mask"
            continue
        # Preserve the original call and all disrupted coordinates for review.
        check["reason"] = "independent_skips" if inner else "concordant_complete_ends"
        check["stop_offsets"] = [
            i for i in range(a, b, 3) if seq[i : i + 3] in {"TGA", "TAG", "TAA"}
        ]
        item.update(
            original_reason=item["reason"],
            original_decision=item["decision"],
            decision="trim_candidate",
            proposed_mask=[a, b],
            applied=True,
            reason=check["reason"],
        )
        report["masked"].append((a, b))
    report["masked"].sort()
