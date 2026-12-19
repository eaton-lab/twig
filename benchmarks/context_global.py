"""Rebuild the exact archived Twig graph once and vary only MCL inflation."""

import argparse
import csv
import json
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np

from twig.seqlab.families import _load_search, _read_mcl
from twig.seqlab.family_context import _checked
from twig.seqlab.family_graph import _write_graph
from twig.seqlab.phases import _pool
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_GRID = (1.1, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0)


def _partition(groups, n):
    """Canonicalize by the lowest inventory index to compare partitions across runs."""
    labels = np.full(n, -1, dtype=np.int32)
    for group in groups:
        labels[group] = min(group)
    if (labels < 0).any():
        raise TwigError("Missing protein")
    return labels


def _baseline(members, ids):
    first = {}
    baseline = np.empty(len(ids), dtype=np.int32)
    with members.open() as s:
        for i, (row, (assembly, pid)) in enumerate(
            zip(csv.DictReader(s, delimiter="\t"), ids, strict=True)
        ):
            if row["assembly"] != assembly or row["protein_id"] != pid:
                raise TwigError("Membership IDs disagree with search")
            key = row["orthogroup"]
            baseline[i] = first.setdefault(key, i) if key else i
    return baseline


def _run(root, out):
    out.mkdir()
    search = root / "search"
    fam = root / "families"
    receipt = json.loads((fam / "twig-families.json").read_text())
    _checked(search / "search.json", receipt["search_sha256"])
    members = _checked(fam / "memberships.tsv", receipt["memberships_sha256"])
    _checked(fam / "unassigned.tsv", receipt["unassigned_sha256"])
    source, ids, lengths = _load_search(search)
    ids, lengths, hits = _pool(source, ids, lengths)
    baseline = _baseline(members, ids)
    version = subprocess.check_output(["mcl", "--version"], text=True).splitlines()[0]
    if version != receipt["mcl"] or receipt["inflation"] != 1.2:
        raise TwigError("Unexpected baseline")
    n = len(ids)
    started = monotonic()
    # Pair normalization produces temporary sparse intermediates. Keep only
    # the final checksum-matched graph and the compact assignments on Burg.
    with TemporaryDirectory() as tmp:
        graph = _write_graph(search, hits, lengths, receipt["scoring"], 4, Path(tmp))
        _checked(graph, receipt["graph_sha256"])
        shutil.copyfile(graph, out / "graph.mci")
    graph = _checked(out / "graph.mci", receipt["graph_sha256"])
    graph_time = monotonic() - started
    print("Verified graph", n, receipt["graph_sha256"], graph_time, flush=True)

    def cluster(value):
        start = monotonic()
        with TemporaryDirectory() as wd:
            result = Path(wd) / "clusters.mci"
            with (out / f"{value}.log").open("w") as log:
                subprocess.run(
                    [
                        "mcl",
                        str(graph),
                        "-I",
                        str(value),
                        "-o",
                        str(result),
                        "-te",
                        "4",
                        "-V",
                        "all",
                    ],
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=True,
                )
            labels = _partition(_read_mcl(result, n), n)
        if value == 1.2 and not np.array_equal(labels, baseline):
            raise TwigError("MCL did not reproduce archived groups")
        target = out / f"{value}.npy"
        np.save(target, labels, allow_pickle=False)
        counts = np.bincount(labels)
        stats = dict(
            inflation=value,
            seconds=round(monotonic() - start, 2),
            families=int((counts > 1).sum()),
            singletons=int((counts == 1).sum()),
            largest=int(counts.max()),
            sha256=digest_file(target),
        )
        print(stats, flush=True)
        return stats

    with ThreadPoolExecutor(max_workers=8) as executor:
        stats = list(executor.map(cluster, _GRID))
    _checked(members, receipt["memberships_sha256"])
    _checked(graph, receipt["graph_sha256"])
    (out / "results.json").write_text(
        json.dumps(
            dict(
                graph=receipt["graph_sha256"],
                members=receipt["memberships_sha256"],
                graph_seconds=graph_time,
                n=n,
                version=version,
                grid=stats,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("-o", type=Path, required=True)
    args = parser.parse_args()
    _run(args.root, args.o)
