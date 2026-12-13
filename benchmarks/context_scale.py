"""Test the biggest graph panels without the guide intersection or 144-copy limit."""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

from family_context import _align, _checked, _table
from twig.locus.annotation import _translate, _unique_fasta
from twig.utils import TwigError


def _rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _time(task):
    name, source, g, inp, out, iteration = task
    folder = out / f"{name}-{g}"
    folder.mkdir()
    raw = _checked(Path(inp["path"]), inp["sha256"])
    dna = {n.split()[0]: s.upper() for n, s in _unique_fasta(raw)}
    rows = sorted(
        (r for r in _rows(source / g / "members.tsv") if r["state"] == "preview"),
        key=lambda r: int(r["idx"]),
    )
    seq = [dna[r["protein"]] for r in rows]
    protein = [_translate(s).removesuffix("*") for s in seq]
    panel = list(range(len(rows)))
    modes = ["whole", "high", "context"]
    result = []
    # Rotate order to spread costs of starting a process on a cold filesystem.
    for mode in modes[iteration:] + modes[:iteration]:
        groups = {int(r["idx"]): r[mode] for r in rows}
        if set(groups) != set(panel) or not all(groups.values()):
            raise TwigError(f"Partial partition for {name} {g}")
        start = monotonic()
        with TemporaryDirectory(dir=folder) as tmp:
            aligned = _align(Path(tmp), folder, mode, groups, panel, seq, protein)
        if set(aligned) != set(panel):
            raise TwigError(f"Missing copies for {name} {g}")
        result.append(
            dict(
                dataset=name,
                family=g,
                method=mode,
                seconds=round(monotonic() - start, 3),
                copies=len(panel),
                blocks=len(set(groups.values())),
                input_bases=sum(map(len, seq)),
                output_cells=sum(map(len, aligned.values())),
            )
        )
        print(result[-1], flush=True)
    return result


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genomes", type=Path, required=True)
    parser.add_argument("--rna", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("-o", type=Path, required=True)
    args = parser.parse_args()
    tasks = []
    for name, source in [("genomes", args.genomes), ("rna", args.rna)]:
        if args.o.resolve().is_relative_to(source.resolve()):
            raise TwigError("Use a fresh sibling directory")
        manifest = {r["family"]: r for r in _rows(source / "inputs.tsv")}
        eligible = json.loads((source / "report.json").read_text())["families"]
        sizes = {
            r["family"]: int(r["graph"])
            for r in _rows(source / "summary.tsv")
            if r["method"] == "whole"
        }
        for k, g in enumerate(sorted(eligible, key=lambda g: (-sizes[g], g))[:3]):
            tasks.append((name, source, g, manifest[g], args.o, k))
    args.o.mkdir()
    with ProcessPoolExecutor(args.workers) as pool:
        _table(
            args.o / "timings.tsv",
            (item for scores in pool.map(_time, tasks) for item in scores),
        )


if __name__ == "__main__":
    _main()
