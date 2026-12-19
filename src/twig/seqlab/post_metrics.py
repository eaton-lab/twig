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


def _codon_support(retained, input_samples, assembly_map=None):
    """Count each input assembly once at each fully callable aligned codon."""
    assembly_map = assembly_map or {}
    input_samples = {assembly_map.get(t, t) for t in input_samples}
    length = len(next(iter(retained.values()), "")) // 3
    coverage = [set() for _ in range(length)]
    for name, seq in retained.items():
        assembly = name.partition("__")[0]
        for i in range(length):
            if all(base in _DNA for base in seq[3 * i : 3 * i + 3].upper()):
                coverage[i].add(assembly_map.get(assembly, assembly))
    # Keep the denominator fixed across profiles. Dropping a gappy assembly must
    # not improve occupancy simply by removing it from the denominator.
    threshold = max(2, (len(input_samples) + 1) // 2)
    shared = sum(len(samples) >= threshold for samples in coverage)
    occupancy = sum(map(len, coverage)) / (length * len(input_samples)) if length else 0
    return shared, occupancy
