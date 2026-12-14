"""Experimental codon reliability using consistency across protein alignments."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.locus.annotation import _translate

from .protein_alignment import _protein_msa


def _gap_distance(raw):
    """Return one-based column distances from internal gaps, ignoring partial ends."""
    width = len(next(iter(raw.values()))) // 3
    gaps = set()
    for seq in raw.values():
        if len(seq) != width * 3:
            raise ValueError("Expected rectangular codon alignment")
        # Terminal missing data in a fragment do not imply an internal indel.
        left = len(seq) - len(seq.lstrip("-"))
        right = len(seq.rstrip("-"))
        if left % 3 or right % 3:
            raise ValueError("Partial codon gap")
        for j in range(left, right, 3):
            if seq[j : j + 3] == "---":
                gaps.add(j // 3 + 1)
            elif "-" in seq[j : j + 3]:
                raise ValueError("Partial codon gap")
    # The nearest indel can lie on either side of a retained column.
    result = {}
    for indices in (range(1, width + 1), range(width, 0, -1)):
        last = None
        for j in indices:
            if j in gaps:
                last = j
            d = abs(last - j) if last is not None else width + 1
            result[j] = min(d, result.get(j, d))
    return result


def _placements(raw, alternative):
    """Count pairs split by another MSA using within-copy residue ordinals."""
    if (
        raw.keys() != alternative.keys()
        or len({len(s) for s in alternative.values()}) != 1
    ):
        raise ValueError("Perturbation changed tips or emitted ragged alignment")
    columns = [Counter() for _ in range(len(next(iter(raw.values()))) // 3)]
    for name, row in raw.items():
        new = alternative[name]
        if _translate(row.replace("---", "")) != new.replace("-", ""):
            raise ValueError("Perturbation changed residues")
        indices = iter(i for i, x in enumerate(new) if x != "-")
        for j in range(0, len(row), 3):
            if row[j : j + 3] != "---":
                columns[j // 3][next(indices)] += 1
    return {
        j: sum(c.values()) - max(c.values(), default=0)
        for j, c in enumerate(columns, 1)
    }


def _perturb(raw, *, fast=False):
    """Perturb the guide alignment without consulting codon ancestry or fitted rates."""
    proteins = {n: _translate(s.replace("---", "")) for n, s in raw.items()}
    if any("*" in s or not s for s in proteins.values()):
        raise ValueError("Requires intact translations")
    with TemporaryDirectory() as tmp:
        # Reversing both residues and input order changes gap tie breaking.
        alt = _protein_msa(
            {n: proteins[n][::-1] for n in reversed(proteins)}, Path(tmp), fast=fast
        )
    return _placements(raw, {n: s[::-1] for n, s in alt.items()})


def _stable_columns(raw, original):
    """Select stable primary codons before observing any test or simulation label."""
    if (
        list(sorted(original)) != list(range(1, len(original) + 1))
        or not original
        or any(a >= b for a, b in zip(original.values(), list(original.values())[1:]))
    ):
        raise ValueError("Expected an ordered primary-to-raw map")
    distances = _gap_distance(raw)
    if not set(original.values()) <= distances.keys():
        raise ValueError("Column outside raw alignment")
    displaced = _perturb(raw, fast=True)
    return {j: displaced[i] for j, i in original.items()}


def _subset(rows, keep):
    """Restrict intact codon columns in original order, preserving sequence IDs."""
    if not rows or not keep or list(keep) != sorted(set(keep)) or min(keep) < 1:
        raise ValueError("Expected unique, ordered, one-based codon positions")
    width = len(next(iter(rows.values())))
    if (
        width % 3
        or max(keep) * 3 > width
        or any(len(s) != width for s in rows.values())
    ):
        raise ValueError("Invalid alignment dimensions")
    return {n: "".join(s[3 * j - 3 : 3 * j] for j in keep) for n, s in rows.items()}
