"""Benchmark only. Add uncertain copies inside children before merging profiles."""

import argparse
import json
from pathlib import Path
from time import perf_counter

from twig.cli.subcommands import get_parser_align_cds
from twig.locus.annotation import _translate
from twig.seqlab.align_cds import _write_fasta_records
from twig.seqlab.protein_alignment import _align_experimental, _protein_msa

from .placement import _fasta
from .score import _read
from .simulate import _digest


def _merge(profiles, work):
    """Align projected profiles with opaque partial codons and restore exact DNA."""
    proteins = {}
    codons = {}
    path = work / "profiles.txt"
    with path.open("w") as f:
        for profile in profiles:
            first = len(proteins) + 1
            for n, s in profile.items():
                if n in proteins or len(s) % 3:
                    raise ValueError(f"Invalid child copy {n}")
                codons[n] = [s[i : i + 3] for i in range(0, len(s), 3)]
                # Treat partial codons and stops as occupied but unknown
                # residues. Never replace the corresponding source triplet.
                proteins[n] = "".join(
                    "-" if c == "---" else _translate(c).replace("*", "X")
                    for c in codons[n]
                )
            print(*range(first, len(proteins) + 1), file=f)
    merged = _protein_msa(proteins, work, merge=path)
    nt = {}
    for n, s in merged.items():
        source = iter(c for c in codons[n] if c != "---")
        nt[n] = "".join("---" if x == "-" else next(source) for x in s)
        if next(source, None) is not None:
            raise ValueError("Unplaced source triplet")
    for profile in profiles:
        # A profile constraint must retain all internal positional homology.
        cols = zip(*[nt[n] for n in profile], strict=True)
        rows = list(cols)
        visible = [
            c
            for i in range(0, len(rows), 3)
            if any(b != "-" for col in rows[i : i + 3] for b in col)
            for c in rows[i : i + 3]
        ]
        if visible != list(zip(*profile.values(), strict=True)):
            raise ValueError("Merged profile changed an internal codon")
    return nt


def _one(pre, guide, work):
    work.mkdir(parents=True)
    start = perf_counter()
    records = _fasta(pre)
    evidence = Path(str(pre) + ".homolog-blocks.json")
    profiles = []
    for i, child in enumerate(guide["eligible"]):
        selection = [(k, v) for k, v in records.items() if guide["child"][k] == child]
        if len(selection) < 2:
            raise ValueError("Child lost too many copies")
        fasta = _write_fasta_records(selection, work / f"in{i}.fa")
        out = work / f"child{i}.fa"
        args = get_parser_align_cds().parse_args(
            [
                "-i",
                str(fasta),
                "-o",
                str(out),
                "--engine",
                "hybrid",
                "--pre-evidence",
                str(evidence),
            ]
        )
        _align_experimental(args)
        profiles.append(_fasta(out))
    merged = _merge(profiles, work)
    if {k: s.replace("-", "").replace("!", "") for k, s in merged.items()} != records:
        raise ValueError("Child-first merge does not recover the pretrimmed CDS")
    output = _write_fasta_records([(n, merged[n]) for n in records], work / "merged.fa")
    summary = dict(
        seconds=perf_counter() - start,
        pre=_digest(pre),
        output=_digest(output),
        profiles=len(profiles),
    )
    (work / "timing.json").write_text(json.dumps(summary) + "\n")
    print(work.name, summary, flush=True)


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    root = args.project.resolve()
    allowed = {
        r["family"]
        for r in _read(root / "calibration/alignment-groups.tsv")
        if r["coverage"] and float(r["coverage"]) == 1
    }
    panel = [
        r["group"] for r in _read(root / "scores/panel.tsv") if r["group"] in allowed
    ][:12]
    for g in panel:
        arm = root / "guided"
        published = arm / "twig-post" / g
        receipt_file = published / "family.json"
        if args.partial and not receipt_file.is_file():
            continue
        row = json.loads(receipt_file.read_text())["family"]
        if row[1] != "completed":
            if args.partial:
                continue
            raise ValueError(f"Incomplete guided alignment {g}")
        pre = (arm / row[5]).parents[2] / "twig-pre" / g / "pre.nt.fa"
        work = root / "child-first" / g
        if (work / "timing.json").is_file():
            receipt = json.loads((work / "timing.json").read_text())
            if (
                _digest(pre) != receipt["pre"]
                or _digest(work / "merged.fa") != receipt["output"]
            ):
                raise ValueError(f"Stale {g}")
            continue
        spec = json.loads((published / "inputs.json").read_text())
        _one(pre, spec["guide"], work)


if __name__ == "__main__":
    _main()
