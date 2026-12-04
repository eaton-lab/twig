"""Check codon profile placements against a fixed-backbone protein alignment."""

from __future__ import annotations

import csv
from pathlib import Path
from subprocess import PIPE

from twig.locus.annotation import _translate
from twig.seqlab.align_cds import _parse_fasta_records, _write_fasta_records
from twig.utils import TwigError
from twig.utils.provenance import capture_artifact, run_command

_DNA = frozenset("ACGT")


def _protein_backbone(sequence: str) -> str:
    residues = []
    for i in range(0, len(sequence), 3):
        codon = sequence[i : i + 3]
        residues.append("-" if codon == "---" else _translate(codon).replace("*", "X"))
    return "".join(residues)


def _placement_map(
    path: Path, peptides: dict[str, str], aligned: dict[str, str]
) -> dict[str, dict[int, int]]:
    """Check the MAFFT correspondence against both input and output residues."""
    result = {}
    with path.open(newline="") as stream:
        for row in csv.reader(stream, skipinitialspace=True):
            if not row or row[0].startswith("#"):
                continue
            if row[0].startswith(">"):
                name = row[0][1:].strip()
                if name not in peptides or name in result:
                    raise TwigError(f"Unexpected MAFFT placement ID: {name}")
                result[name] = {}
                continue
            if not result or len(row) != 3:
                raise TwigError("Malformed MAFFT placement record")
            residue, original, target = (field.strip() for field in row)
            i = int(original) - 1
            j = int(target) - 1 if target != "-" else None
            positions = result[name]
            if (
                i != len(positions)
                or not 0 <= i < len(peptides[name])
                or peptides[name][i] != residue.upper()
                or (j is not None and not 0 <= j < len(aligned[name]))
                or (j is not None and aligned[name][j] != residue.upper())
            ):
                raise TwigError(f"Inconsistent MAFFT placement for {name}")
            positions[i] = j
    if result.keys() != peptides.keys():
        raise TwigError("Missing candidate records in MAFFT placement map")
    for name, positions in result.items():
        assigned = [j for j in positions.values() if j is not None]
        if len(positions) != len(peptides[name]) or assigned != [
            j for j, aa in enumerate(aligned[name]) if aa != "-"
        ]:
            raise TwigError(f"Incomplete or reordered MAFFT placement for {name}")
    return {
        name: {i: j for i, j in pos.items() if j is not None}
        for name, pos in result.items()
    }


def _mafft_placement(
    executable: str, out: Path, backbone: dict[str, str], peptides: dict[str, str]
) -> dict[str, dict[int, int]]:
    # A private alias avoids tool-specific truncation or interpretation of sample IDs.
    lookup = {
        name: f"rescue_{i}"
        for i, name in enumerate(sorted(backbone.keys() | peptides.keys()))
    }
    proteins = {lookup[name]: _protein_backbone(seq) for name, seq in backbone.items()}
    additions = {lookup[name]: seq for name, seq in peptides.items()}
    references = _write_fasta_records(list(proteins.items()), out / "backbone.aa.fa")
    targets = _write_fasta_records(list(additions.items()), out / "candidates.aa.fa")
    output = out / "mafft.aa.fa"
    placement = targets.with_suffix(targets.suffix + ".map")
    for path in (references, targets):
        capture_artifact(path, "mafft_input")
    with output.open("w") as stream:
        process = run_command(
            [
                executable,
                "--amino",
                "--auto",
                "--thread",
                "1",
                "--addfull",
                str(targets),
                "--mapout",
                str(references),
            ],
            stdout=stream,
            stderr=PIPE,
            text=True,
            check=False,
        )
    for path in (output, placement):
        capture_artifact(path, "mafft_output")
    if process.returncode or not placement.is_file():
        raise TwigError(process.stderr or "MAFFT did not write its placement map")
    rows = _parse_fasta_records(output)
    aligned = {header.split()[0]: seq.upper() for header, seq in rows}
    width = len(next(iter(proteins.values())))
    if (
        len(aligned) != len(rows)
        or aligned.keys() != proteins.keys() | additions.keys()
        or any(len(seq) != width for seq in aligned.values())
        or any(aligned[name] != seq for name, seq in proteins.items())
    ):
        raise TwigError("MAFFT did not preserve the exact protein backbone")
    maps = _placement_map(placement, additions, aligned)
    return {name: maps[lookup[name]] for name in peptides}


def _macse_placement(
    sequence: str, original_columns: list[int], peptide_length: int
) -> dict[int, int]:
    columns = {offset: i for i, offset in enumerate(original_columns)}
    placements = {}
    consumed = 0
    for offset in range(0, len(sequence), 3):
        codon = sequence[offset : offset + 3]
        index = consumed // 3
        # Only compare complete codons in the original frame. Counts through
        # insertions and frameshift symbols still track the source CDS offsets.
        if (
            offset in columns
            and consumed % 3 == 0
            and index < peptide_length
            and set(codon) <= _DNA
        ):
            placements[index] = columns[offset]
        consumed += sum(base not in "-!" for base in codon)
    return placements


def _concordant_profiles(
    executable: str,
    out: Path,
    backbone: dict[str, str],
    expanded: dict[str, str],
    original_columns: list[int],
    peptides: dict[str, str],
) -> tuple[dict[str, str], dict[str, dict]]:
    independent = _mafft_placement(executable, out, backbone, peptides)
    projected = {}
    results = {}
    for name, protein in peptides.items():
        macse = _macse_placement(expanded[name], original_columns, len(protein))
        mafft = independent[name]
        shared = macse.keys() & mafft.keys()
        agree = {macse[pos] for pos in shared if macse[pos] == mafft[pos]}
        projected[name] = "".join(
            expanded[name][p : p + 3] if i in agree else "---"
            for i, p in enumerate(original_columns)
        )
        results[name] = dict(
            macse_placed=len(macse),
            mafft_placed=len(mafft),
            both_placed=len(shared),
            agree=len(agree),
        )
    return projected, results
