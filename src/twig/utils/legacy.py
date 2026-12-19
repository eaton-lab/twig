"""Read results written before Twig renamed taxa to samples and assemblies."""

from __future__ import annotations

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
