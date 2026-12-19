"""Separate assembly labels from the samples they belong to."""

from collections import defaultdict
from itertools import product

from twig.utils import TwigError


def _identity_rows(path, required):
    """Validate assembly and sample identity in an ingested sample sheet.

    Each row is one assembly. ``assembly`` labels it and must be unique.
    ``id`` names the sample (one organism) and defaults to the assembly
    label; haplotypes of one sample repeat its id with distinct
    ``haplotype`` labels. Rows gain ``sample`` (the id) for internal use.
    """
    from twig.seqlab.isoform_map import _open_text, _reader
    from twig.seqlab.protein_identity import _validate_sample

    seen = set()
    phases = defaultdict(set)
    with _open_text(path) as stream:
        rows = _reader(stream, path, {"assembly", *required})
        for row in rows:
            where = f"{path}:{rows.line_num}"
            if None in row or None in row.values():
                raise TwigError(f"{where}: malformed sample row")
            assembly = row["assembly"]
            _validate_sample(assembly, seen, where)
            seen.add(assembly)
            sample = row.get("id") or assembly
            _validate_sample(sample, set(), where)
            phase = row.get("haplotype", "")
            if phase:
                _validate_sample(phase, set(), where)
            # Haplotypes of one sample need distinct labels; an unphased
            # assembly cannot share its sample with any other row.
            known = phases[sample]
            if known and (not phase or phase in known or "" in known):
                raise TwigError(
                    f"{where}: sample {sample} repeats without a distinct haplotype"
                )
            known.add(phase)
            row["sample"] = sample
            yield row
    if not seen:
        raise TwigError(f"{path}: the sample sheet is empty")


def _identity(row):
    return {k: row.get(k, "") for k in ("sample", "haplotype")}


def _assemblies(path):
    """Map each assembly to its sample and haplotype when the sheet has ids."""
    rows = list(_identity_rows(path, set()))
    if not any("id" in r for r in rows):
        return {}
    return {r["assembly"]: _identity(r) for r in rows}


def _assembly_map(identities):
    """Map each assembly label to its sample."""
    return {k: v["sample"] for k, v in identities.items()}


def _pool(source, ids, lengths):
    """Pool assembly hit blocks into samples before fitting RBH thresholds."""
    import numpy as np

    identities = source.get("assembly_identities")
    if not identities:
        return ids, lengths, source["hits"]
    if set(identities) != {s["assembly"] for s in source["assemblies"]}:
        raise TwigError("Assembly identities differ from the searched assemblies")
    samples = _assembly_map(identities)
    groups = defaultdict(list)
    for i, sample in enumerate(source["assemblies"]):
        groups[samples[sample["assembly"]]].append(i)
    if len(groups) < 2:
        raise TwigError("Families require at least two samples")
    if len(groups) == len(lengths):
        return ids, lengths, source["hits"]
    offsets = np.cumsum([0, *map(len, lengths)])
    members = list(groups.values())
    # Keep matrix row order and the MCL-to-original-copy lookup in lockstep,
    # even when haplotype rows were interleaved with unrelated assemblies.
    ordered = [
        p for group in members for i in group for p in ids[offsets[i] : offsets[i + 1]]
    ]
    sizes = [np.concatenate([lengths[i] for i in g]) for g in members]
    records = {(rec["query"], rec["target"]): rec for rec in source["hits"]}
    pooled = []
    for i, j in product(range(len(members)), repeat=2):
        parts = [
            [(records[a, b], len(lengths[a]), len(lengths[b])) for b in members[j]]
            for a in members[i]
        ]
        pooled.append(dict(query=i, target=j, parts=parts))
    return ordered, sizes, pooled


def _pool_block(search, parts):
    """Keep all cross-haplotype scores, removing actual self-hits only."""
    from scipy import sparse

    from twig.seqlab.family_graph import _read_block

    return sparse.bmat(
        [
            [
                _read_block(
                    search / r["path"], r["sha256"], (a, b), r["query"] == r["target"]
                )
                for r, a, b in row
            ]
            for row in parts
        ],
        format="csr",
    )
