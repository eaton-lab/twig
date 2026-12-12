"""Separate assembly namespaces, specimens and biological taxa."""

from collections import defaultdict
from itertools import product

from twig.utils import TwigError


def _identity_rows(path, required):
    """Validate assembly identity once, preserving the old flat manifest schema."""
    from twig.seqlab.isoform_map import _open_text, _reader
    from twig.seqlab.protein_identity import _validate_sample

    seen = set()
    individuals = {}
    specimens = defaultdict(set)
    with _open_text(path) as stream:
        rows = _reader(stream, path, {"taxon", *required})
        for row in rows:
            where = f"{path}:{rows.line_num}"
            if None in row or None in row.values():
                raise TwigError(f"{where}: malformed sample row")
            assembly = row.get("sample", row["taxon"])
            _validate_sample(assembly, seen, where)
            seen.add(assembly)
            taxon = row["taxon"]
            _validate_sample(taxon, set(), where)
            phase = row.get("haplotype", "")
            individual = row.get("individual", "") or row.get("specimen_id", "")
            if phase and ("sample" not in row or not individual):
                raise TwigError(f"{where}: phased rows require sample and individual")
            if "sample" in row:
                if (
                    row.get("individual")
                    and row.get("specimen_id")
                    and individual != row["specimen_id"]
                ):
                    raise TwigError(f"{where}: individual and specimen_id disagree")
                if phase:
                    _validate_sample(phase, set(), where)
                # Repeated taxa must be traceable to a specific individual.
                known = specimens[taxon]
                if known and (not individual or "" in known):
                    raise TwigError(
                        f"{where}: repeated taxon {taxon} requires individual on all rows"
                    )
                known.add(individual)
                phases, sexes = individuals.setdefault(
                    (taxon, individual), (set(), set())
                )
                if (
                    phase in phases
                    or phases
                    and (not individual or not phase or "" in phases)
                ):
                    raise TwigError(
                        f"{where}: duplicate or ambiguous individual/haplotype for {taxon}"
                    )
                phases.add(phase)
                if row.get("sex", "").lower() not in {"", "unknown"}:
                    sexes.add(row["sex"].lower())
                    if len(sexes) > 1:
                        raise TwigError(f"{where}: conflicting sex for one individual")
                row["individual"] = individual
                row["biological_taxon"] = taxon
                # Existing file lookups and native GFF checks are assembly-scoped.
                row["taxon"] = assembly
            elif "biological_taxon" in row:
                raise TwigError(f"{where}: use sample and taxon for assembly identity")
            yield row
    if not seen:
        raise TwigError(f"{path}: the sample manifest is empty")


def _identity(row):
    return {
        k: row.get(k, "")
        for k in ("biological_taxon", "individual", "haplotype", "sex")
    }


def _assemblies(path):
    return {
        r["taxon"]: _identity(r) for r in _identity_rows(path, set()) if "sample" in r
    }


def _taxon_map(identities):
    return {k: v["biological_taxon"] for k, v in identities.items()}


def _pool(source, ids, lengths):
    """Pool assembly hit blocks into biological taxa before fitting RBH thresholds."""
    import numpy as np

    identities = source.get("assemblies")
    if not identities:
        return ids, lengths, source["hits"]
    if set(identities) != {s["taxon"] for s in source["samples"]}:
        raise TwigError("Assembly identities differ from the searched samples")
    taxa = _taxon_map(identities)
    groups = defaultdict(list)
    for i, sample in enumerate(source["samples"]):
        groups[taxa[sample["taxon"]]].append(i)
    if len(groups) < 2:
        raise TwigError("Families require at least two biological taxa")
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
