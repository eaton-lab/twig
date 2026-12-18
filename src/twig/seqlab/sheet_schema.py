"""The sample sheet columns Twig accepts, and how ingest normalizes a sheet.

Users write ``id`` (one organism, one tree tip) and an optional
``haplotype``. Twig's commands and receipts identify assemblies by the older
internal columns ``taxon``, ``sample`` and ``individual``; ``normalize``
derives those so the ingested sheet carries both. Deprecated user columns are
translated with a warning until the cleanup release.
"""

from __future__ import annotations

import re
from collections import Counter
from difflib import get_close_matches

from twig.utils.exceptions import TwigError

# Column -> short description, used for messages and the reference page.
IDENTITY = {
    "id": "One organism: the tip label in every tree. Required.",
    "haplotype": "Haplotype label when one id has several phased assemblies.",
}
FILES = {
    "genome": "Genome FASTA.",
    "gff": "GFF3 for the genome, or transcript-coordinate GFF for a transcriptome.",
    "cds": "CDS FASTA. Derived by ingest when missing.",
    "pep": "Protein FASTA. Derived by ingest when missing.",
    "transcripts": "Assembled transcripts (transcriptomes).",
    "seqid_map": "Two-column TSV of GFF to genome contig names.",
    "corset_clusters": "Corset clusters.txt (transcriptomes).",
    "assembler_parent_map": "protein_id, parent_id TSV (transcriptomes).",
    "id_map": "Explicit annotation, CDS and protein IDs for locus validation.",
    "phase_review": "Reviewed phase convention JSON for locus validation.",
    "validation_manifest": "manifest.json of a completed locus-validation run.",
}
SETTINGS = {
    "source_kind": "genome (default) or transcriptome.",
    "genetic_code": "NCBI translation table; 1 (default) or 11.",
    "cds_phase": "gff (default) or infer.",
    "isoforms": "collapsed silences the missing parent map warning.",
    "isoform_pattern": "Regex with a (?P<gene>...) group for transcript names.",
    "reference_role": "anchor or supplemental, for graft reference review.",
    "assembly_release": "Assembly accession or version label.",
    "annotation_release": "Annotation release or version label.",
}
# Written by ingest; accepted on input so an ingested sheet can be re-ingested.
INGEST_OUTPUTS = {
    "provided_cds": "Original CDS when ingest derived or filtered a new one.",
    "provided_pep": "Original proteins when ingest derived or filtered new ones.",
    "provided_corset_clusters": "Original Corset file behind assembler_parent_map.",
    "taxon": "Internal: the id.",
    "sample": "Internal: the assembly label, id or id_h<haplotype>.",
    "individual": "Internal: the id.",
}
ALLOWED_VALUES = {
    "source_kind": {"genome", "transcriptome"},
    "cds_phase": {"gff", "infer"},
    "isoforms": {"collapsed"},
    "reference_role": {"anchor", "supplemental"},
}
# Codes whose amino-acid assignments equal the standard table. Codes that
# reassign codons (most mitochondrial codes) would need per-sample
# translation throughout align, which Twig does not do yet.
GENETIC_CODES = {"1", "11"}
# Deprecated column -> replacement shown in the warning.
DEPRECATED = {
    "taxon": "id",
    "sample": "id and haplotype",
    "individual": "id",
    "specimen_id": "id",
    "annotation": "gff",
    "proteins": None,
    "compartment": None,
    "sex": None,
}
CANONICAL = {**IDENTITY, **FILES, **SETTINGS}
PATH_COLUMNS = tuple(FILES)
_LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")


def _suggest(column):
    match = get_close_matches(column, [*CANONICAL, *DEPRECATED], n=1, cutoff=0.75)
    return f" Did you mean {match[0]}?" if match else ""


def _check_label(value, column, where):
    if not _LABEL.fullmatch(value) or "__" in value:
        raise TwigError(
            f"{where}: {column} {value!r} must start with a letter or digit and use "
            "only letters, digits, periods, underscores or hyphens (no '__')."
        )


def _from_old_identity(rows, path):
    """Convert taxon (and sample/individual) sheets to id and haplotype."""
    individuals = {}
    for row in rows:
        taxon = row.get("taxon") or row.get("specimen_id") or ""
        person = row.get("individual") or row.get("specimen_id") or taxon
        individuals.setdefault(taxon, set()).add(person)
        row["id"] = taxon
    if merged := sorted(t for t, people in individuals.items() if len(people) > 1):
        raise TwigError(
            f"{path}: taxon {merged[0]} has several individuals. Twig no longer "
            "merges individuals into one taxon; give each individual its own id."
        )


def normalize(
    fields: list[str], rows: list[dict], path
) -> tuple[list[str], list[dict], list[str]]:  # noqa: E501
    """Check a user sheet against the schema and add Twig's internal columns.

    Parameters
    ----------
    fields : list of str
        Header columns, in order.
    rows : list of dict
        Sheet rows.
    path : pathlib.Path
        Sheet path, for messages.

    Returns
    -------
    tuple
        The output header (canonical and internal columns, then any other
        columns the user kept), the normalized rows, and warning messages.

    Raises
    ------
    TwigError
        For a missing ``id``, repeated id/haplotype pairs, an id repeated
        without haplotypes, invalid labels, or values outside the allowed set.
    """
    warnings = []
    known = {*CANONICAL, *INGEST_OUTPUTS, *DEPRECATED}
    for column in fields:
        if column not in known:
            warnings.append(
                f"{path}: column {column!r} is not used by Twig and is kept "
                f"unchanged.{_suggest(column)}"
            )
    # An ingested sheet carries the internal columns next to id.
    internal = {"taxon", "sample", "individual"} if "id" in fields else set()
    for column in fields:
        if column in DEPRECATED and column not in internal:
            new = DEPRECATED[column]
            warnings.append(
                f"{path}: column {column!r} is deprecated"
                + (f"; use {new}." if new else " and ignored.")
                + " It will stop working in a later release."
            )
    if "id" not in fields:
        if "taxon" not in fields and "specimen_id" not in fields:
            raise TwigError(f"{path}: the sample sheet needs an id column")
        _from_old_identity(rows, path)
    seen = Counter()
    for number, row in enumerate(rows, 2):
        where = f"{path}:{number}"
        if row.get("annotation") and not row.get("gff"):
            row["gff"] = row["annotation"]
        if not row.get("id"):
            raise TwigError(f"{where}: id is empty")
        _check_label(row["id"], "id", where)
        haplotype = row.get("haplotype", "")
        if haplotype:
            _check_label(haplotype, "haplotype", where)
        seen[row["id"], haplotype] += 1
        for column, values in ALLOWED_VALUES.items():
            if row.get(column) and row[column] not in values:
                raise TwigError(
                    f"{where}: {column} must be one of {', '.join(sorted(values))} "
                    f"(got {row[column]!r})"
                )
        code = row.get("genetic_code") or "1"
        if code not in GENETIC_CODES:
            raise TwigError(
                f"{where}: genetic_code {code} reassigns codons, which Twig cannot "
                "translate yet. Supported: 1 and 11 (plant nuclear, plastid and "
                "mitochondrial genes)."
            )
    if repeated := sorted(k for k, n in seen.items() if n > 1 and k[1]):
        raise TwigError(f"{path}: id {repeated[0][0]} repeats the same haplotype")
    ids = Counter(row["id"] for row in rows)
    for row in rows:
        if ids[row["id"]] > 1 and not row.get("haplotype"):
            raise TwigError(
                f"{path}: id {row['id']} appears on several rows; give each a "
                "distinct haplotype or a different id."
            )
    phased = any(row.get("haplotype") for row in rows)
    for row in rows:
        # Internal identity: one assembly label per row, grouped by id.
        haplotype = row.get("haplotype", "")
        row["taxon"] = row["id"]
        if phased:
            # "1" gives s1_h1; a label such as "hap1" gives s1_hap1.
            prefix = "h" if haplotype[:1].isdigit() else ""
            row["sample"] = (
                f"{row['id']}_{prefix}{haplotype}" if haplotype else row["id"]
            )
            row["individual"] = row["id"]
        else:
            row.pop("sample", None)
            row.pop("individual", None)
        for column in ("specimen_id", "annotation", "proteins", "compartment", "sex"):
            row.pop(column, None)
    order = [*IDENTITY, "taxon", *(["sample", "individual"] if phased else [])]
    order += [c for c in [*FILES, *SETTINGS, *INGEST_OUTPUTS] if c not in order]
    present = {key for row in rows for key, value in row.items() if value}
    out = [c for c in order if c in present or c in ("id", "taxon")]
    out += [c for c in fields if c not in out and c not in DEPRECATED]
    return out, rows, warnings
