"""Resolve explicitly ordered GFF3 gene features without changing CDS records."""

from collections import defaultdict

from twig.utils.exceptions import TwigError


class _OrderedGenes:
    """Collect only rows declared as parts of a single INSDC gene."""

    def __init__(self, path):
        self.path = path
        self._parts = defaultdict(list)
        self._identity = {}

    def _add(self, fields, attrs, line):
        """Defer ordered rows and leave ordinary gene declarations untouched."""
        if attrs.get("is_ordered", "").lower() != "true":
            return False
        gid = attrs.get("ID")
        if not gid:
            raise TwigError(f"{self.path}:{line}: ordered gene requires a GFF3 ID")
        # Segment-specific range and partial attributes can differ. Require
        # agreement on locus identity, source, feature type and orientation.
        identity = (
            fields[0],
            fields[1],
            fields[2],
            fields[6],
            *(attrs.get(k) for k in ("Parent", "gene_id", "locus_tag", "Name")),
        )
        previous, first = self._identity.setdefault(gid, (identity, line))
        if previous != identity:
            raise TwigError(
                f"{self.path}:{line}: conflicting ordered gene {gid!r} "
                f"(first declared at line {first}). Check contig, strand and locus identifiers."
            )
        try:
            lo, hi = int(fields[3]), int(fields[4])
        except ValueError as exc:
            raise TwigError(f"{self.path}:{line}: invalid gene coordinates") from exc
        if not 1 <= lo <= hi:
            raise TwigError(f"{self.path}:{line}: invalid gene interval")
        self._parts[gid].append((lo, hi, line))
        return True

    def _intervals(self):
        """Yield disjoint one-based segments in genomic order, even on the minus strand."""
        for gid, rows in self._parts.items():
            rows.sort()
            for left, right in zip(rows, rows[1:]):
                if right[0] <= left[1]:
                    raise TwigError(
                        f"{self.path}:{right[2]}: overlapping parts of ordered gene {gid!r} "
                        f"at lines {left[2]} and {right[2]}"
                    )
            identity, _ = self._identity[gid]
            contig, _, _, strand, *_ = identity
            yield contig, gid, strand, tuple((lo, hi) for lo, hi, _ in rows)
