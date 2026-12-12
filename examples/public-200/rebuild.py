"""Rebuild the worked-example inputs using full FASTAs from the listed releases."""

import argparse
import csv
import gzip
import hashlib
import re
from pathlib import Path
from tempfile import TemporaryDirectory


def _sequences(path):
    with path.open("rb") as f:
        compressed = f.read(2) == b"\x1f\x8b"
    with gzip.open(path, "rt") if compressed else path.open() as f:
        parts = []
        for line in f:
            if line.startswith(">"):
                if parts:
                    yield "".join(parts).upper()
                parts = []
            elif line.strip():
                parts.append(line.strip())
        if parts:
            yield "".join(parts).upper()


def _materialize(records, releases, coverage, sources, out):
    """Use exact sequence digests so provider changes cannot silently alter the example."""
    with gzip.open(records, "rt") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    taxa = sorted({r["taxon"] for r in rows})
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", t) for t in taxa):
        raise ValueError("Invalid sample label in the public record inventory")
    with sources.open() as f:
        paths = {r["taxon"]: r for r in csv.DictReader(f, delimiter="\t")}
    with releases.open() as f:
        expected = {r["taxon"]: r for r in csv.DictReader(f, delimiter="\t")}
    if out.exists() or set(taxa) - paths.keys():
        raise ValueError(
            "Supply a new directory and a source manifest covering the panel"
        )
    # Publish the example only after the inputs from every source match.
    with TemporaryDirectory(dir=out.parent) as tmp:
        root = Path(tmp) / "example"
        inputs = root / "inputs"
        inputs.mkdir(parents=True)
        families = root / "families"
        families.mkdir()
        for kind in ("cds", "pep"):
            (inputs / kind).mkdir()
        with (inputs / "samples.tsv").open("w") as samples:
            print("taxon", "pep", "cds", "gff", "genome", sep="\t", file=samples)
            for t in taxa:
                references = []
                for kind in ("gff", "genome"):
                    ref = (sources.parent / paths[t][kind]).resolve(strict=True)
                    digest = hashlib.sha256()
                    with ref.open("rb") as f:
                        for block in iter(lambda: f.read(1024 * 1024), b""):
                            digest.update(block)
                    if digest.hexdigest() != expected[t][kind + "_sha256"]:
                        raise ValueError(
                            f"{t}: {kind} file differs from the recorded release"
                        )
                    references.append(str(ref))
                copies = [r for r in rows if r["taxon"] == t]
                for kind in ("cds", "pep"):
                    needed = {r[f"{kind}_sha256"] for r in copies}
                    sequences = {}
                    for seq in _sequences(sources.parent / paths[t][kind]):
                        digest = hashlib.sha256(seq.encode()).hexdigest()
                        if digest in needed:
                            sequences[digest] = seq
                    if missing := needed - sequences.keys():
                        raise ValueError(
                            f"{t}: {len(missing)} {kind} sequences differ or are missing"
                        )
                    with (inputs / kind / f"{t}.fa").open("w") as f:
                        for r in copies:
                            print(
                                ">"
                                + (
                                    r["source_protein_id"]
                                    if kind == "pep"
                                    else r["source_cds_id"]
                                ),
                                sequences[r[f"{kind}_sha256"]],
                                sep="\n",
                                file=f,
                            )
                print(
                    t, f"pep/{t}.fa", f"cds/{t}.fa", *references, sep="\t", file=samples
                )
        (root / "coverage.tsv").write_bytes(coverage.read_bytes())
        # Represent the archived assignments in the same format as twig families.
        # Only an actual search and clustering run can issue its inventory receipt.
        with (families / "memberships.tsv").open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(("orthogroup", "taxon", "protein_id"))
            writer.writerows(
                (r["orthogroup"], r["taxon"], r["exported_id"]) for r in rows
            )
        root.rename(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sources",
        type=Path,
        required=True,
        help="TSV of taxon, cds, pep, gff and genome paths",
    )
    parser.add_argument(
        "--records", type=Path, default=Path(__file__).with_name("records.tsv.gz")
    )
    parser.add_argument(
        "--releases", type=Path, default=Path(__file__).with_name("releases.tsv")
    )
    parser.add_argument(
        "--coverage", type=Path, default=Path(__file__).with_name("coverage.tsv")
    )
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    _materialize(args.records, args.releases, args.coverage, args.sources, args.output)
