"""Resolve assembly and biological sample identity across alignment stages."""


def _taxon(name, rows):
    row = rows.get(name, {})
    return (
        row.get("biological_taxon")
        or row.get("taxon")
        or (name.partition("__")[0] if "__" in name else "")
    )


def _sample_taxon(name, policy):
    sample = name.partition("__")[0]
    return policy.get("taxon_map", {}).get(sample, sample)
