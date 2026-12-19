"""Trace frame evidence without modifying alignment rows or inferring missing bases."""

import csv
import hashlib
import json
from pathlib import Path

from twig.locus.annotation import _unique_fasta
from twig.seqlab.frame_audit import _markers
from twig.seqlab.private_insertions import _restore_private, _source_positions
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader

_FIELDS = (
    "copy_id status peer_samples_checked placement events paired_intervals".split()
)


def _codons(row):
    return [
        (i // 3 + 1, row[i : i + 3].upper())
        for i in range(0, len(row), 3)
        if row[i : i + 3] != "---"
    ]


def _projection(raw, final):
    """Find only unambiguous codon correspondences under column loss and masking."""

    # Greedy subsequences from opposite ends bound all compatible projections.
    # Never pick one occurrence of a repeated motif or force a match to a mask.
    def scan(source, target):
        indices = {}
        stream = iter(source)
        for dest, token in target:
            for col, original in stream:
                if original == token or all(
                    a == b or b == "N" for a, b in zip(original, token, strict=True)
                ):
                    indices[dest] = col
                    break
            else:
                return None
        return indices

    left = scan(raw, final)
    right = scan(reversed(raw), reversed(final))
    if left is None or right is None:
        return {}
    return {left[j]: (j, token) for j, token in final if left[j] == right[j]}


def _events(raw, filtered, intervals, audit, private=(), *, expected_sha256=None):
    """Report positions in source CDS, pretrim sequence and both alignment axes."""
    rows = _codons(raw)
    restored = _restore_private(raw, private)
    if expected_sha256 is not None:
        # The FASTA checksum cannot detect a missing entry or a substitution
        # in the separate insertion record. Check even copies without markers.
        sequence = restored.replace("!", "").replace("-", "").upper()
        if hashlib.sha256(sequence.encode()).hexdigest() != expected_sha256:
            raise TwigError("Private insertion record disagrees with pretrimmed CDS")
    size = len(restored) - restored.count("!") - restored.count("-")
    observed = set(_markers(restored))
    supported = {
        (e["offset"], e["missing"]): e for e in audit.get("supported_events", [])
    }
    if not observed and not supported:
        return []
    if sum(b - a for a, b in intervals) != size:
        raise TwigError("Frame table and retained CDS intervals disagree")
    positions = {}
    offsets = _source_positions(raw, private)
    for col, codon in rows:
        for base in codon:
            if base not in "!-":
                positions[next(offsets)] = (col, codon)
    mapped = _projection(rows, _codons(filtered)) if filtered else {}
    result = []
    for pos, missing in sorted(observed | supported.keys()):
        if not 0 <= pos < size:
            raise TwigError("Partial codon outside pretrimmed CDS")
        col, codon = positions.get(pos, (None, None))
        final, token = mapped.get(col, (None, None))
        cursor = pos
        original = None
        for a, b in intervals:
            if cursor < b - a:
                original = a + cursor + 1
                break
            cursor -= b - a
        event = supported.get((pos, missing), {})
        seen = (pos, missing) in observed
        result.append(
            dict(
                kind="terminal_padding"
                if pos + 3 - missing == size
                else "internal_partial",
                observed=seen,
                missing=missing,
                peer_samples=sorted(event.get("peers", {})),
                marked_nearby=event.get("marked", seen),
                original_nt=original,
                pretrim_nt=pos + 1,
                raw_codon=col,
                filtered_codon=final,
                projection="private_insertion"
                if col is None
                else "copy_excluded"
                if filtered is None
                else "removed_or_ambiguous"
                if final is None
                else "masked"
                if token != codon
                else "retained",
            )
        )
    return result


def _write_frames(pre, aligned, post, *, engine=None):
    """Publish one audited row per alignment copy, including post-filter exclusions."""
    raw = aligned.resolve()
    ev = Path(str(pre.resolve()) + ".homolog-blocks.json")
    if engine is None:
        engine = json.loads(Path(str(raw) + ".engine.json").read_text())
    for path, key in [
        (pre, "input_sha256"),
        (ev, "pre_evidence_sha256"),
        (raw, "output_sha256"),
    ]:
        if digest_file(path) != engine[key]:
            raise TwigError(f"Changed frame evidence input: {path}")
    trim = json.loads(ev.read_text())["sequences"]
    audit = engine["frame_audit"]["copies"]
    private = engine.get("private_insertions", {}).get("copies", {})
    compact = engine.get("hybrid_settings", {}).get("insertion-policy", "all") != "all"
    if compact and "copies" not in engine.get("private_insertions", {}):
        raise TwigError("Missing private insertion record for frame evidence")
    final = post.with_suffix(".nt.fa")
    has_filter = final.is_file()
    filtered = dict(_unique_fasta(final)) if has_filter else {}
    target = post.with_suffix(".frames.tsv")
    temp = target.with_suffix(".tmp")
    with temp.open("w", newline="") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(_FIELDS)
        for name, row in _unique_fasta(raw):
            details = audit.get(name, {})
            events = _events(
                row,
                filtered.get(name),
                trim[name]["retained_intervals"],
                details,
                private.get(name, ()),
                expected_sha256=trim[name]["trimmed_cds_sha256"] if compact else None,
            )
            if not has_filter:
                for event in events:
                    event["projection"] = "unassessed"
            writer.writerow(
                [
                    name.split()[0],
                    details.get("status", "not_screened"),
                    details.get("peer_samples_checked", 0),
                    engine["placements"][name]["placed_by"],
                    json.dumps(events),
                    json.dumps(details.get("paired_intervals", [])),
                ]
            )
    temp.replace(target)
    return dict(file=target.name, sha256=digest_file(target))


def _frame_rows(path):
    with path.open(newline="") as stream:
        reader = DictReader(stream, delimiter="\t")
        if reader.fieldnames != _FIELDS:
            raise TwigError(f"Unexpected frame evidence table: {path}")
        for row in reader:
            yield (
                row.pop("copy_id"),
                dict(
                    row,
                    events=json.loads(row["events"]),
                    paired_intervals=json.loads(row["paired_intervals"]),
                ),
            )


def _baseline_frames(root, group, record):
    """Link a revision to its immutable original table, including a retried family."""
    paths = [
        rel
        for rel in record["files"]
        if Path(rel).parts[-3:] == ("twig-post", group, "filtered.frames.tsv")
    ]
    if not paths:
        return None
    path = (root / paths[0]).resolve()
    if (
        len(paths) != 1
        or not path.is_relative_to(root.resolve())
        or digest_file(path) != record["files"][paths[0]]
    ):
        raise TwigError(f"{group}: invalid baseline frame evidence")
    return dict(path=str(path), sha256=record["files"][paths[0]])


def _export_baseline(root, pins):
    """Preserve original coordinates separately from any revised alignment axes."""
    if not pins:
        return None
    dest = root / "baseline-frames.tsv"
    with dest.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["family", *_FIELDS])
        for group, pin in sorted(pins.items()):
            path = Path(pin["path"])
            if digest_file(path) != pin["sha256"]:
                raise TwigError(
                    f"{group}: baseline frame table changed during revision"
                )
            with path.open(newline="") as original:
                reader = csv.reader(original, delimiter="\t")
                if next(reader, None) != _FIELDS:
                    raise TwigError(f"{group}: invalid baseline frame table")
                for row in reader:
                    writer.writerow([group, *row])
    return digest_file(dest)
