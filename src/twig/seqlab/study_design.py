"""Named recipient comparisons independent of family assignment and annotation."""

import re
from dataclasses import dataclass

from twig.utils import TwigError
from twig.utils.legacy import DictReader


@dataclass(frozen=True)
class _Contrast:
    mode: str
    focal: frozenset[str]
    relatives: frozenset[str]

    def _pools(self, sample, samples):
        """Leave co-descendants out of both pools for an ancestral comparison."""
        inside = self.focal | self.relatives
        near = self.relatives if self.mode == "ancestral" else inside - {sample}
        return near, samples - inside


def _study(path, samples):
    """Validate every comparison before graph reconstruction or MCL."""
    contrasts = {}
    fields = ["contrast", "mode", "focal", "relatives"]
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = DictReader(f, delimiter="\t")
        if sorted(reader.fieldnames or []) != sorted(fields):
            raise TwigError(f"{path}: expected columns {', '.join(fields)}")
        for row in reader:
            where = f"{path}:{reader.line_num}"
            if None in row or not all(row.values()):
                raise TwigError(f"{where}: incomplete or extra study fields")
            name, mode = row["contrast"], row["mode"]
            if (
                not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name)
                or name in contrasts
            ):
                raise TwigError(f"{where}: invalid or repeated contrast {name!r}")
            if mode not in ("terminal", "ancestral"):
                raise TwigError(f"{where}: mode must be terminal or ancestral")
            focal, relatives = (
                [x.strip() for x in row[k].split(",")] for k in fields[2:]
            )
            labels = set(focal + relatives)
            if labels - samples:
                raise TwigError(f"{where}: unknown samples {sorted(labels-samples)}")
            if len(labels) != len(focal + relatives) or not samples - labels:
                raise TwigError(
                    f"{where}: use distinct labels and leave outside samples"
                )
            if mode == "ancestral" and len(focal) < 2:
                raise TwigError(
                    f"{where}: ancestral requires at least two focal descendants"
                )
            contrasts[name] = _Contrast(mode, frozenset(focal), frozenset(relatives))
    if not contrasts:
        raise TwigError(f"{path}: no study contrasts")
    return contrasts
