"""Secondary exploratory precision and recall check with per-copy masks at 16 samples."""

import argparse
import json
from pathlib import Path

from twig.seqlab.selection_guard import _mask_split_copies

from .score import _read
from .selection_audit import _source
from .simulate import _digest, _tsv
from .assembly_scale import _metrics, _write


def _cells(root):
    scores = []
    for i in range(400):
        group = f"N{i:04}"
        folder = root / "data" / group / "16"
        out = root / "cells" / group
        out.mkdir(parents=True, exist_ok=True)
        truth = json.loads((folder.parent / "truth.json").read_bytes())
        raw, primary, original, source, _ = _source(folder, truth)
        alt = _mask_split_copies(raw, primary, original)
        # Only use the simulation truth to score the frozen alignment.
        _write(out / "masked.nt.fa", alt)
        masked = [
            (n, j)
            for n, s in alt.items()
            for j in original
            if s[3 * j - 3 : 3 * j] == "NNN"
        ]
        lookup = {
            (n, j): source[n, k]
            for n, s in alt.items()
            for j, k in original.items()
            if s[3 * j - 3 : 3 * j] not in ("NNN", "---")
        }
        m = _metrics(alt, lookup, truth, set(alt))
        guard = _read(root / "panels" / group / "16" / "assessed.tsv")[0]
        if _digest(folder / "phylogeny.nt.fa") != guard["baseline"]:
            raise ValueError(group)
        touched = {j for n, j in masked}
        scores.append(
            dict(
                group=group,
                fold=i // 4 % 5,
                masked=len(masked),
                retained=len(lookup),
                changed=len(touched),
                agreement=int(
                    touched == set(map(int, filter(None, guard["dropped"].split(","))))
                ),
                masked_cells=",".join(f"{n}:{j}" for n, j in masked),
                **m,
            )
        )
    _tsv(root / "cells/scores.tsv", scores)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    _cells(p.parse_args().root)
