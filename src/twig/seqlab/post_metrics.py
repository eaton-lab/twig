"""Shared alignment measurements for calibration and per-family post-filtering."""

from collections import Counter

_DNA = set("ACGT")


def _informative_sites(rows):
    """Count sites with two or more observations of at least two bases."""
    total = 0
    for col in zip(*rows.values(), strict=True):
        counts = Counter(base.upper() for base in col if base.upper() in _DNA)
        total += sum(count >= 2 for count in counts.values()) >= 2
    return total


def _utility(shared, maximum, occupancy, weight):
    return weight * shared / max(1, maximum) + (1 - weight) * occupancy


def _codon_support(retained, input_taxa, taxon_map=None):
    """Count each input taxon once at each fully callable aligned codon."""
    taxon_map = taxon_map or {}
    input_taxa = {taxon_map.get(t, t) for t in input_taxa}
    length = len(next(iter(retained.values()), "")) // 3
    coverage = [set() for _ in range(length)]
    for name, seq in retained.items():
        taxon = name.partition("__")[0]
        for i in range(length):
            if all(base in _DNA for base in seq[3 * i : 3 * i + 3].upper()):
                coverage[i].add(taxon_map.get(taxon, taxon))
    # Keep the denominator fixed across profiles. Dropping a gappy taxon must
    # not improve occupancy simply by removing it from the denominator.
    threshold = max(2, (len(input_taxa) + 1) // 2)
    shared = sum(len(taxa) >= threshold for taxa in coverage)
    occupancy = sum(map(len, coverage)) / (length * len(input_taxa)) if length else 0
    return shared, occupancy
