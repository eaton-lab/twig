"""Resolve assembly and biological sample identity across alignment stages."""


def _assembly(name, rows):
    row = rows.get(name, {})
    return (
        row.get("sample")
        or row.get("assembly")
        or (name.partition("__")[0] if "__" in name else "")
    )


def _sample_assembly(name, policy):
    sample = name.partition("__")[0]
    return policy.get("assembly_map", {}).get(sample, sample)
