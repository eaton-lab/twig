"""Reassess alternative translations against the selected copy representatives."""

from collections import defaultdict
from copy import copy

from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab.frame_audit import _markers
from twig.utils import TwigError


def _peer_blocks(report, peers):
    """Keep ungapped query/target spans in input CDS bases, in peers list order."""
    return [
        sorted(
            {
                (frame + 3 * a, frame + 3 * b, 3 * c, 3 * d)
                for _, blocks in peers[assembly][frame, target]
                for a, b, c, d in blocks
            }
        )
        for assembly, target, frame, _ in report["peers"]
    ]


def _covers(spans, start, end):
    """Require continuous coverage within a single representative or anchor."""
    cursor = start
    for a, b in sorted(spans):
        if a > cursor:
            break
        cursor = max(cursor, b)
        if cursor >= end:
            return True
    return False


def _local_hits(row, selected, guide, own):
    """Project only surviving subject bases back onto original query intervals."""
    primary, shifted = defaultdict(list), defaultdict(list)
    discarded = defaultdict(list)
    for (assembly, target, frame, _), blocks in zip(
        row["peers"], row["peer_blocks"], strict=True
    ):
        assembly = guide.get("assembly_map", {}).get(assembly, assembly)
        if assembly == own or _sample_assembly(target, guide) == own:
            continue
        for q0, q1, s0, s1 in blocks:
            if q1 - q0 != s1 - s0 or not (0 <= q0 < q1 and 0 <= s0 < s1):
                raise TwigError("Invalid homologous frame block")
            if target not in selected:
                if frame:
                    discarded[target].append((q0, q1))
                continue
            # A selected isoform may have lost the actual matching segment.
            for a, b in selected[target]:
                lo, hi = max(a, s0), min(b, s1)
                if lo < hi:
                    dest = shifted if frame else primary
                    key = target if frame else (assembly, target)
                    dest[key].append((q0 + lo - s0, q0 + hi - s0))
    return primary, shifted, discarded


def _review_frame(name, row, selected, guide, minimum):
    """Require local corroboration, separately for every surviving flagged interval."""
    retained = row.get("retained_intervals")
    if not retained or not row.get("alternate_frame") or "peer_blocks" not in row:
        # Older pretrim checkpoints lack per-target coordinates. Never clear
        # uncertainty on the strength of a whole-protein score alone.
        return dict(route="macse", reason="missing_frame_blocks", intervals=[])
    own = row.get("sample") or _sample_assembly(name, guide)
    primary, shifted, discarded = _local_hits(row, selected, guide, own)
    anchors = defaultdict(list)
    for target, a, b in row.get("projected_support", []):
        anchors[target].append((a, b))
    windows = []
    offset = 0
    for left, right in retained:
        for lo, hi in row["alternate_frame"]:
            a, b = max(left, lo), min(right, hi)
            if a >= b:
                continue
            expected = {
                assembly
                for (assembly, _), spans in primary.items()
                if _covers(spans, a, b)
            }
            projected = {k for k, spans in anchors.items() if _covers(spans, a, b)}
            # An anchor can supply at most one missing vote. A study genome
            # used in both roles cannot vote for itself or be counted twice.
            independent = (
                {_sample_assembly(k, guide) for k in projected} - expected - {own}
            )
            supported = (
                len(expected) >= 2 and len(expected) + bool(independent) >= minimum
            )
            active = sorted(
                k
                for k, spans in shifted.items()
                if any(x < b and y > a for x, y in spans)
            )
            removed = sorted(
                k
                for k, spans in discarded.items()
                if any(x < b and y > a for x, y in spans)
            )
            # The shortcut is deliberately narrow. Active competition or a
            # local gap in expected-frame evidence needs the fixed-core check.
            clear = (
                supported
                and bool(removed)
                and not active
                and not any(frame for _, _, frame, _ in row.get("reference_hits", []))
            )
            windows.append(
                dict(
                    input_nt=[a, b],
                    trimmed_nt=[offset + a - left, offset + b - left],
                    expected_samples=sorted(expected),
                    anchors=sorted(projected),
                    shifted_representatives=active,
                    shifted_discarded=removed,
                    cleared=clear,
                )
            )
        offset += right - left
    if all(w["cleared"] for w in windows):
        reason = "discarded_isoforms_only" if windows else "trimmed_away"
        return dict(route="original_frame", reason=reason, intervals=windows)
    return dict(route="macse", reason="unresolved_local_frame", intervals=windows)


def _enrich_frames(args, projected, additions, work, reviews):
    """Return the verified nucleotide placement, including partial codons."""
    from twig.seqlab.align_cds import (
        _align_to_backbone,
        _BackboneChanged,
        _profile_records,
        _write_fasta_records,
    )

    # MACSE sees opaque IDs. Its additions never become the reference for
    # an overlap or identity test, even if it can place them without a shift.
    ids = {n: f"copy{i}" for i, n in enumerate([*projected, *additions])}
    base = _write_fasta_records(
        [(ids[n], s) for n, s in projected.items()], work / "frame-core.fa"
    )
    check = copy(args)
    check.input = _write_fasta_records(
        [(ids[n], s) for n, s in additions.items()], work / "frame-test.fa"
    )
    check.outpath = work / "frame-aligned.fa"
    check.seq_lr = [".*"]
    check._source_names = {v: k for k, v in ids.items()}
    try:
        _align_to_backbone(check, base, True, False, stage_snapshot=False)
    except _BackboneChanged:
        # A changed profile provides no valid placements. Keep the independently
        # aligned core and ordinary additions. Other backend errors propagate.
        for name in additions:
            reviews[name]["macse"] = "changed_core"
        return projected, dict.fromkeys(additions, "macse_changed_core")
    aligned = _profile_records(check.outpath, aligned=True)
    placed = {name: aligned[ids[name]] for name in projected}
    excluded = {}
    for name, seq in additions.items():
        rec = reviews[name]
        row = aligned.get(ids[name])
        if row is None:
            rec["macse"] = "not_placed"
            excluded[name] = "macse_not_placed"
            continue
        placed[name] = row
        # A partial codon at either end is padding, not an internal shift.
        intervals = [v["trimmed_nt"] for v in rec.get("intervals", [])]
        markers = [
            dict(
                offset=pos,
                missing=missing,
                internal=0 < pos and pos + 3 - missing < len(seq),
                overlaps_hit=any(
                    a < pos + 3 - missing and pos < b for a, b in intervals
                ),
            )
            for pos, missing in _markers(row)
        ]
        rec["markers"] = markers
        if any(m["internal"] for m in markers):
            rec["macse"] = "internal_partial_codon"
        else:
            rec["macse"] = "terminal_padding" if markers else "no_marker"
    return placed, excluded
