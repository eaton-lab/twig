"""Project-wide exclusions applied to completed codon alignments."""

import csv
import fcntl
import hashlib
import os
import re
from contextlib import contextmanager
from io import StringIO
from tempfile import NamedTemporaryFile

from twig.locus.annotation import _unique_fasta
from twig.seqlab.orthogroup_cds import _coverage_counts
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader

FIELDS = ["orthogroup", "scope", "target", "alignment_sha256", "reason", "reviewer"]
SCOPES = {"inference", "full", "sample", "codons"}


def _read_exclusions(root):
    path = root / "exclusions.tsv"
    try:
        raw = path.read_bytes()
    except FileNotFoundError:
        raw = ("\t".join(FIELDS) + "\n").encode()
    rows = DictReader(StringIO(raw.decode(), newline=""), delimiter="\t")
    if rows.fieldnames != FIELDS:
        raise TwigError(f"{path}: invalid exclusion manifest columns")
    groups = {}
    for row in rows:
        group, scope, target, sha, reason, reviewer = (row[k] for k in FIELDS)
        entries = groups.setdefault(group, {})
        if (
            None in row
            or not all((group, target, reason, reviewer))
            or scope not in SCOPES
            or (scope, target) in entries
            or (scope == "inference" and target != "family")
            or (scope == "codons" and not re.fullmatch(r"[0-9a-f]{64}", sha or ""))
            or (scope != "codons" and sha != "")
        ):
            raise TwigError(
                f"{path}: invalid or duplicate exclusion for {group}/{target}"
            )
        entries[scope, target] = row
    return raw, groups


@contextmanager
def _exclusion_writer(root):
    # Serialise updates from separate live review sessions of the same project.
    with (root / ".exclusions.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        yield


def _write_exclusions(root, groups):
    with NamedTemporaryFile(
        mode="w", newline="", encoding="utf-8", dir=root, delete=False
    ) as stream:
        temp = stream.name
        try:
            writer = csv.DictWriter(stream, FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for _, entries in sorted(groups.items()):
                writer.writerows(row for _, row in sorted(entries.items()))
            stream.flush()
            os.fsync(stream.fileno())
            os.replace(temp, root / "exclusions.tsv")
        finally:
            if os.path.exists(temp):
                os.unlink(temp)


def _coverage(policy, samples):
    samples = {policy.get("assembly_map", {}).get(t, t) for t in samples}
    if "coverage_groups" in policy:
        rules = {
            name: (v["min_samples"], set(v["samples"]))
            for name, v in policy["coverage_groups"].items()
        }
        observed, failed = _coverage_counts(samples, rules)
        return dict(observed=observed, failed=failed)
    return dict(
        observed={"all": len(samples)},
        failed=[] if len(samples) >= policy["min_samples"] else ["all"],
    )


def _codon_range(target, count):
    match = re.fullmatch(r"([1-9][0-9]*)-([1-9][0-9]*)", target)
    if match:
        start, end = map(int, match.groups())
        if start <= end <= count:
            return range(start - 1, end)
    raise TwigError(f"Enter a codon range from 1 to {count}, such as 1-3")


def _excluded_copies(entries, copies):
    samples = {target for scope, target in entries if scope == "sample"}
    return {target for scope, target in entries if scope == "full"} | {
        pid for pid, row in copies.items() if row["assembly"] in samples
    }


def _edited_alignment(source, sha, members, entries, *, expected_ids=None):
    """Filter copies and codons in the baseline coordinate system."""
    source_rows = list(_unique_fasta(source))
    if digest_file(source) != sha:
        raise TwigError(f"Alignment changed: {source}")
    ids = {header.split()[0] for header, _ in source_rows}
    if not members <= ids or (expected_ids is not None and expected_ids != ids):
        raise TwigError(f"Alignment and retained copies disagree: {source}")
    lengths = {len(seq) for _, seq in source_rows}
    if len(lengths) != 1 or not (width := next(iter(lengths))) or width % 3:
        raise TwigError(f"Expected a nonempty alignment with complete codons: {source}")
    removed = set()
    for (scope, target), row in entries.items():
        if scope != "codons":
            continue
        if row["alignment_sha256"] != sha:
            raise TwigError(
                f"Codon exclusion {target} belongs to an earlier alignment: {source}"
            )
        removed.update(_codon_range(target, width // 3))
    if len(removed) * 3 == width:
        return b"", ""
    columns = [start for start in range(0, width, 3) if start // 3 not in removed]
    chunks = []
    for header, seq in source_rows:
        if header.split()[0] in members:
            filtered = (
                "".join(seq[start : start + 3] for start in columns) if removed else seq
            )
            chunks.append(f">{header}\n{filtered}\n")
    raw = "".join(chunks).encode()
    return raw, hashlib.sha256(raw).hexdigest()
