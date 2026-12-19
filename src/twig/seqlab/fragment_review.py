"""Report candidate fragment decisions at original CDS coordinates."""

import re
from dataclasses import dataclass

from twig.utils import TwigError

_STOP = {"TGA", "TAA", "TAG"}
# DIAMOND 2.2.9 can emit -_ within a subject deletion run. It
# consumes one subject residue, never a query residue or an identity.
_BTOP = re.compile(r"[0-9]+|(?:[A-Z*]{2})+|-[A-Z*_]|[A-Z*]-")


@dataclass(frozen=True)
class _Trace:
    """Paired and identical query residues in one ordered DIAMOND traceback."""

    frame: int
    subject_length: int
    subject_start: int
    subject_end: int
    paired: int
    identical: int
    skipped: tuple

    def counts(self, start, stop):
        # Keep whole residues in this query frame, including after a frameshift.
        lo = max(0, (start - self.frame + 2) // 3)
        hi = max(lo, (stop - self.frame) // 3)
        span = (1 << (hi - lo)) - 1
        return (self.paired >> lo & span).bit_count(), (
            self.identical >> lo & span
        ).bit_count()


def _trace(frame, qstart, qend, sstart, send, slen, btop, blocks):
    """Decode aligned pairs and identities independently of nucleotide masking."""
    if not (0 <= frame <= 2 and 1 <= qstart <= qend and 1 <= sstart <= send <= slen):
        raise TwigError("Invalid DIAMOND traceback coordinates")
    q, s = qstart - 1, sstart - 1
    paired = identical = 0
    # Group consecutive substitutions. A single bit mask for a stretch of
    # mismatches still counts every aligned pair, with no identities added.
    tokens = _BTOP.findall(btop)
    if "".join(tokens) != btop:
        raise TwigError("Invalid DIAMOND BTOP traceback")
    for token in tokens:
        if token[0].isdigit():
            count = int(token)
            if count > qend - q:
                raise TwigError("DIAMOND BTOP traceback exceeds its query")
            identical |= ((1 << count) - 1) << q
        elif token[0] == "-":
            s += 1
            continue
        elif token[-1] == "-":
            q += 1
            continue
        else:
            count = len(token) // 2
        paired |= ((1 << count) - 1) << q
        q += count
        s += count
    if not btop or q != qend or s != send or not 0 <= sstart - 1 < send <= slen:
        raise TwigError("DIAMOND BTOP traceback does not match its coordinates")
    skipped = tuple(
        (3 * before[1], 3 * after[0])
        for before, after in zip(blocks, blocks[1:])
        if after[0] > before[1] and 0 <= after[2] - before[3] <= 2
    )
    return _Trace(frame, slen, sstart - 1, send, paired, identical, skipped)


def _strong(trace, a, b):
    pairs, identities = trace.counts(a, b)
    return pairs >= 4 and 3 * pairs >= 0.70 * (b - a) and 2 * identities >= pairs


def _anomalous_end(seq, side, a, b):
    """Find a coding boundary while retaining the terminal stop or initial ATG."""
    edge = b if side == "left" else a
    for offset in (0, -3, 3, -6, 6):
        i = edge + offset
        if i < 0 or i + 3 > len(seq) or i % 3:
            continue
        if side == "right" and seq[i : i + 3] in _STOP and a <= i + 3 < len(seq):
            return [i + 3, len(seq)], "stop_at_supported_end"
        if (
            side == "left"
            and i <= b
            and seq[i : i + 3] == "ATG"
            and any(seq[j : j + 3] in _STOP for j in range(0, i, 3))
        ):
            return [0, i], "start_after_upstream_stop"
    return None, None


def _review_fragments(
    seq, report, subjects, own, quorum, genome_backed, minimum, terminal_minimum
):
    """Return report-only decisions; each supporting hit is a single collinear HSP."""
    windows = report["supported"]
    if not windows:
        return []
    core_start, core_end = windows[0][0], windows[-1][1]
    result = []
    # Consider the entire interval between quorum anchors even when the old
    # trimmer excised only part. This preserves context around alternative exons.
    gaps = [
        (before[1], after[0])
        for before, after in zip(windows, windows[1:])
        if after[0] - before[1] >= minimum and after[0] > before[1]
    ]
    assessed = [("internal", a, b) for a, b in gaps]
    assessed.extend(
        ("left" if a == 0 else "right", a, b)
        for a, b in report["terminal_review_intervals"]
    )
    for side, a, b in assessed:
        inner = side == "internal"
        left = (max(0, a - 30), a)
        right = (b, min(len(seq), b + 30))
        support, weak, bridging, incomplete, conflicting_frame = (
            set(),
            set(),
            set(),
            set(),
            set(),
        )
        reference_ends = set()
        # Require high local identity as well as aligned coverage on the flanks
        # of this very interval. A high overall bit score can come from a remote domain.
        for assembly, name, is_reference, ends, trace in subjects:
            if assembly == own:
                continue
            key = (
                assembly,
                name,
                trace.frame,
                "reference" if is_reference else "family",
            )
            paired, _ = trace.counts(a, b)
            anchored = (side == "left" or _strong(trace, *left)) and (
                side == "right" or _strong(trace, *right)
            )
            if paired:
                if trace.frame:
                    conflicting_frame.add(key)
                if trace.frame == 0 and anchored and _strong(trace, a, b):
                    support.add(key)
                else:
                    weak.add(key)
            if trace.frame or not anchored:
                continue
            if is_reference:
                endpoint = (side == "left" and trace.subject_start <= 2) or (
                    side == "right" and trace.subject_length - trace.subject_end <= 2
                )
                if not paired and (
                    endpoint or any(x <= a and y >= b for x, y in trace.skipped)
                ):
                    reference_ends.add(key)
                continue
            if inner:
                # Flanks on different domains or different HSPs cannot establish a join.
                if not paired and any(x <= a and y >= b for x, y in trace.skipped):
                    bridging.add(key)
            else:
                subject_end = (
                    trace.subject_start <= 2
                    if side == "left"
                    else trace.subject_length - trace.subject_end <= 2
                )
                core_pairs, _ = trace.counts(core_start, core_end)
                full_match = (
                    3 * core_pairs >= 0.70 * (core_end - core_start)
                    and core_pairs >= 0.70 * trace.subject_length
                )
                if not paired and subject_end and full_match:
                    if ends[0 if side == "left" else 1]:
                        bridging.add(key)
                    else:
                        incomplete.add(key)

        def call(decision, reason, proposal=None):
            return dict(
                kind=side,
                interval=[a, b],
                decision=decision,
                reason=reason,
                proposed_mask=proposal,
                supported_hits=sorted(support),
                partial_or_domain_hits=sorted(weak - support),
                concordant_hits=sorted(bridging),
                incomplete_end_hits=sorted(incomplete),
                alternate_frame_hits=sorted(conflicting_frame),
                reference_end_or_skip_hits=sorted(reference_ends),
                applied=False,
            )

        votes = len({hit[0] for hit in bridging})
        start = ((a + 2) // 3) * 3
        internal_stop = inner and any(
            seq[i : i + 3] in _STOP for i in range(start, b - 2, 3)
        )
        if internal_stop:
            response = call("uncertain", "stop_inside_disputed_interval")
        elif support and reference_ends:
            response = call("uncertain", "conflicting_reference_placement_or_isoform")
        elif conflicting_frame:
            response = call("uncertain", "alternative_reading_frame")
        elif support:
            response = call("keep", "interval_and_flanks_on_same_subject")
        elif weak:
            response = call("uncertain", "partial_or_competing_match")
        elif genome_backed:
            response = call("uncertain", "check_own_genome_and_splice_junctions")
        elif votes < quorum:
            response = call(
                "uncertain", "insufficient_independent_flanks_or_complete_ends"
            )
        elif inner:
            response = call("trim_candidate", "independent_collinear_flanks", [a, b])
        else:
            span, reason = _anomalous_end(seq, side, a, b)
            if span and span[1] - span[0] >= terminal_minimum:
                response = call("trim_candidate", reason, span)
            else:
                response = call(
                    "uncertain", "private_end_without_independent_artifact_evidence"
                )
        result.append(response)
    return result
