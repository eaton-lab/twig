"""Reversible storage for single-copy codons outside the protein backbone."""

from twig.utils import TwigError


def _portable(seq):
    """Only unambiguous, full sense codons can leave the alignment."""
    return (
        len(seq) == 3 and set(seq) <= set("ACGT") and seq not in {"TGA", "TAG", "TAA"}
    )


def _compact_slots(slots, ledger):
    """Move private sense codons to the ledger before allocating dense rows."""
    full_added = kept_added = 0
    for pos, size, rows in slots:
        # Even short or synonymous inserts can have a shared history. Preserve
        # successful local alignments intact, including their gappy ends.
        if len(rows) != 1:
            yield pos, size, rows
            full_added += size
            kept_added += size
            continue
        name, seq = next(iter(rows.items()))
        i = 0
        while i < size:
            start = i
            remove = _portable(seq[i : i + 3])
            i += 3
            while i < size and _portable(seq[i : i + 3]) == remove:
                i += 3
            piece = seq[start:i]
            if remove:
                ledger.setdefault(name, []).append(
                    dict(
                        compact_nt=pos + kept_added,
                        expanded_nt=pos + full_added,
                        sequence=piece,
                    )
                )
            else:
                yield pos, len(piece), {name: piece}
                kept_added += len(piece)
            full_added += len(piece)


def _restore_private(row, intervals, *, annotate=False):
    """Restore one copy's omitted codons for checking input bases and marker offsets.

    Only that copy's own codons are restored. The result has a private coordinate
    axis and must never be passed to a multiple alignment method as a shared row.
    """
    if not intervals:
        return row
    parts = []
    cursor = offset = 0
    for entry in intervals:
        boundary = entry["compact_nt"]
        piece = entry["sequence"]
        if (
            not cursor <= boundary <= len(row)
            or boundary % 3
            or not piece
            or len(piece) % 3
            or not all(_portable(piece[i : i + 3]) for i in range(0, len(piece), 3))
        ):
            raise TwigError("Invalid private insertion or compact boundary")
        prefix = row[cursor:boundary]
        offset += len(prefix) - prefix.count("!") - prefix.count("-")
        if annotate:
            entry.update(start_nt=offset, end_nt=offset + len(piece))
        elif (entry["start_nt"], entry["end_nt"]) != (offset, offset + len(piece)):
            raise TwigError("Private insertion offset does not match the compact row")
        parts.extend([prefix, piece])
        offset += len(piece)
        cursor = boundary
    parts.append(row[cursor:])
    return "".join(parts)


def _source_positions(row, intervals):
    """Yield full pretrimmed CDS offsets for the bases in a compact alignment."""
    offset = 0
    entries = iter(intervals)
    next_entry = next(entries, None)
    for j, c in enumerate(row):
        while next_entry is not None and next_entry["compact_nt"] == j:
            offset = next_entry["end_nt"]
            next_entry = next(entries, None)
        if c not in "!-":
            yield offset
            offset += 1
