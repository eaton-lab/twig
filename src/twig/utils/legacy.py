"""Read results written before Twig renamed taxa to samples and assemblies."""

from __future__ import annotations

import csv

# Keys and columns written by earlier releases, mapped to their new names.
RENAMED_KEYS = {
    "min_taxa": "min_samples",
    "min_taxa_map": "min_samples_map",
    "min_taxa_map_sha256": "min_samples_map_sha256",
    "below_min_taxa": "below_min_samples",
    "copies_per_taxon": "copies_per_assembly",
    "affinity_taxon": "affinity_assembly",
    "rescue_taxa": "rescue_assemblies",
    "backbone_min_taxa": "backbone_min_samples",
}


def renamed(value):
    """Translate old key names in a JSON-like value, recursively.

    Parameters
    ----------
    value : object
        A dict, list or scalar loaded from an earlier receipt.

    Returns
    -------
    object
        The same structure with old keys and old string values (such as a
        ``below_min_taxa`` status) given their new names. New keys win when a
        mapping holds both spellings.
    """
    if isinstance(value, dict):
        out = {}
        for key, item in value.items():
            new = RENAMED_KEYS.get(key, key)
            if new != key and new in value:
                continue
            out[new] = renamed(item)
        return out
    if isinstance(value, list):
        return [renamed(item) for item in value]
    if isinstance(value, str):
        return RENAMED_KEYS.get(value, value)
    return value


# Table columns written or expected before the rename.
RENAMED_COLUMNS = {
    "taxon": "assembly",
    "taxa": "samples",
    "min_taxa": "min_samples",
    "taxon_id": "sample_id",
    "biological_taxon": "sample",
}


class DictReader(csv.DictReader):
    """A csv.DictReader that reads old column names under their new names.

    Tables written, or sheets prepared by hand, before Twig renamed taxa to
    samples and assemblies keep working: a ``taxon`` column reads as
    ``assembly``, ``taxa`` as ``samples`` and so on. A new name already in the
    header wins and the old column keeps its name.
    """

    @property
    def fieldnames(self):
        names = super().fieldnames
        if names is not None and not getattr(self, "_renamed", False):
            present = set(names)
            self._fieldnames = [
                RENAMED_COLUMNS[n]
                if n in RENAMED_COLUMNS and RENAMED_COLUMNS[n] not in present
                else n
                for n in names
            ]
            self._renamed = True
        return self._fieldnames

    @fieldnames.setter
    def fieldnames(self, value):
        self._fieldnames = value
        self._renamed = True


def _identity_map(value) -> bool:
    """True for an old ``assemblies`` map of assembly to sample and haplotype."""
    return (
        isinstance(value, dict)
        and bool(value)
        and all(
            isinstance(v, dict) and "sample" in v and set(v) <= {"sample", "haplotype"}
            for v in value.values()
        )
    )


def upgrade_receipt(data: dict) -> dict:
    """Give an older ingest, search, families or graft receipt the current keys.

    Receipts written before samples and assemblies were named listed each
    assembly under ``samples`` and kept each assembly's sample and haplotype
    under ``assemblies``. They now use ``assemblies`` and
    ``assembly_identities``; ``within_sample``, ``by_sample``,
    ``samples_without_parent_maps``, ``locus_validation_samples`` and the
    neighborhood index's ``samples`` became their ``assembly`` forms.

    Parameters
    ----------
    data : dict
        A parsed ``ingest.json``, ``search.json``, ``parameters.json``,
        ``twig-families.json`` or ``prepare.json``. Changed in place.

    Returns
    -------
    dict
        The same object, with current keys.
    """
    if not isinstance(data, dict):
        return data
    if _identity_map(data.get("assemblies")):
        data["assembly_identities"] = data.pop("assemblies")
    if "samples" in data and "assemblies" not in data:
        data["assemblies"] = data.pop("samples")
    for old, new in (
        ("within_sample", "within_assembly"),
        ("samples_without_parent_maps", "assemblies_without_parent_maps"),
        ("locus_validation_samples", "locus_validation_assemblies"),
    ):
        if old in data and new not in data:
            data[new] = data.pop(old)
    for key in ("translation_qc", "generated_identity_links"):
        part = data.get(key)
        if isinstance(part, dict) and "by_sample" in part:
            part.setdefault("by_assembly", part.pop("by_sample"))
    hood = data.get("neighborhoods")
    if isinstance(hood, dict) and "samples" in hood and "assemblies" not in hood:
        hood["assemblies"] = hood.pop("samples")
    # A families receipt nests the search receipt it was built from.
    if isinstance(data.get("search"), dict):
        upgrade_receipt(data["search"])
    return data
