"""Infer length-normalized MCL families and a verified Twig prepare handoff."""

import csv
import fcntl
import itertools
import json
import math
import re
import subprocess
from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from twig.seqlab.diamond_pw import _INVENTORY, _hit_index, _json
from twig.seqlab.family_graph import _write_graph
from twig.seqlab.orthogroup_cds import _sha256
from twig.seqlab.protein_identity import (
    _digest_rows,
    _encode,
    _source_id,
    _validate_sample,
)
from twig.utils.exceptions import TwigError


def _load_search(root):
    receipt = root / "search.json"
    source = json.loads(receipt.read_text())
    if source["format"] != "twig-search-v1" or not source["within_sample"]:
        raise TwigError(
            "Families require a complete all-pairs search including within-sample hits"
        )
    samples = source["samples"]
    by_taxon = {}
    for i, s in enumerate(samples):
        _validate_sample(s["taxon"], by_taxon, receipt)
        by_taxon[s["taxon"]] = i
    if len(samples) < 2:
        raise TwigError("Families require at least two samples")
    inventory = root / "inventory.tsv"
    if _sha256(inventory) != source["inventory_sha256"]:
        raise TwigError(f"{inventory}: protein inventory checksum mismatch")
    ids = [[] for _ in samples]
    sizes = [[] for _ in samples]
    digests = [[] for _ in samples]
    seen = set()
    with inventory.open(newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if tuple(rows.fieldnames or ()) != _INVENTORY:
            raise TwigError(f"{inventory}: invalid columns")
        for row in rows:
            taxon = row["taxon"]
            i = by_taxon.get(taxon)
            eid = row["protein_id"]
            header = row["source_header"].split()
            digest = row["sequence_sha256"]
            if (
                i is None
                or int(row["index"]) != len(ids[i])
                or eid in seen
                or not header
                or row["source_id"] != _source_id(taxon, header[0])
                or eid != f"{taxon}__{_encode(row['source_id'])}"
                or not re.fullmatch("[0-9a-f]{64}", digest)
                or int(row["aa_length"]) < 1
            ):
                raise TwigError(
                    f"{inventory}:{rows.line_num}: invalid or duplicate protein"
                )
            seen.add(eid)
            ids[i].append((taxon, eid))
            sizes[i].append(int(row["aa_length"]))
            digests[i].append((eid, digest))
    for i, s in enumerate(samples):
        if (
            len(ids[i]) != s["count"]
            or not ids[i]
            or _digest_rows(digests[i]) != s["digest"]
        ):
            raise TwigError(f"{inventory}: protein inventory mismatch for {s['taxon']}")
    _hit_index(source)
    return (
        source,
        list(itertools.chain.from_iterable(ids)),
        [np.array(s, dtype=float) for s in sizes],
    )


def _read_mcl(path, total):
    """Parse native MCL rows including continuation lines and isolated proteins."""
    seen = set()
    clusters = []
    reading = False
    finished = False
    start = True
    members = []
    with path.open() as stream:
        for line in stream:
            if not reading:
                reading = line.strip() == "begin"
                continue
            if line.strip() == ")":
                finished = True
                break
            fields = line.strip().split()
            if not fields:
                continue
            if start:
                int(fields.pop(0))  # MCL cluster index
                start = False
            if fields and fields[-1].endswith("$"):
                fields[-1] = fields[-1][:-1]
                start = True
            for value in filter(None, fields):
                index = int(value)
                if not 0 <= index < total or index in seen:
                    raise TwigError(f"{path}: unknown or duplicate MCL member {index}")
                seen.add(index)
                members.append(index)
            if start:
                if not members:
                    raise TwigError(f"{path}: empty MCL cluster")
                clusters.append(sorted(members))
                members = []
    if not (reading and finished and start):
        raise TwigError(f"{path}: incomplete MCL output")
    # The declared matrix domain includes isolated vertices. Native MCL
    # returns them as singleton rows, so an omitted protein is a broken run.
    if len(seen) != total:
        raise TwigError(
            f"{path}: MCL returned {len(seen)} of {total} searched proteins"
        )
    return clusters


def run_families(args):
    """Infer protein families using a verified search inventory and MCL.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed search directory, output, scoring method and MCL settings.

    Returns
    -------
    None
        Prints the memberships path on successful publication.

    Raises
    ------
    TwigError
        For inconsistent inputs, incomplete output or an invalid configuration.
    """
    search = args.search.resolve()
    lock = search / ".lock"
    try:
        # Readers may compare scoring modes concurrently; a search writer
        # must finish publishing its collection before a reader can use it.
        with lock.open("rb") if lock.exists() else nullcontext() as handle:
            if handle:
                fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
            _cluster(args, search)
    except BlockingIOError as exc:
        raise TwigError(f"Another search is using {search}") from exc
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        raise TwigError(f"Family inference failed: {exc}") from exc


def _cluster(args, search):
    output = args.output.absolute()
    if (
        output.exists()
        or output.is_symlink()
        or not math.isfinite(args.inflation)
        or args.inflation <= 1
        or args.threads < 1
    ):
        raise TwigError(
            "Choose a new output directory, positive threads and inflation above 1"
        )
    before = _sha256(search / "search.json")
    source, ids, lengths = _load_search(search)
    output.parent.mkdir(parents=True, exist_ok=True)
    version = subprocess.check_output([args.mcl, "--version"], text=True).splitlines()[
        0
    ]
    with TemporaryDirectory(dir=output.parent, prefix=".twig-families-") as temp:
        tmp = Path(temp)
        out = tmp / "export"
        out.mkdir()
        graph = _write_graph(
            search, source["hits"], lengths, args.scoring, args.threads, tmp
        )
        result = tmp / "clusters.mci"
        cmd = [
            args.mcl,
            str(graph),
            "-I",
            str(args.inflation),
            "-o",
            str(result),
            "-te",
            str(args.threads),
            "-V",
            "all",
        ]
        with (out / "mcl.log").open("w") as log:
            status = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        if status.returncode:
            tail = (out / "mcl.log").read_text(errors="replace").splitlines()[-6:]
            raise TwigError(f"MCL exited with {status.returncode}: " + "\n".join(tail))
        clusters = _read_mcl(result, len(ids))
        families = sorted(
            (c for c in clusters if len(c) > 1), key=lambda c: (-len(c), c[0])
        )
        assigned = {
            idx: f"OG{n:07d}" for n, cluster in enumerate(families) for idx in cluster
        }
        memberships = out / "memberships.tsv"
        with memberships.open("w", newline="") as a, (out / "unassigned.tsv").open(
            "w", newline=""
        ) as b:
            allrows = csv.writer(a, delimiter="\t", lineterminator="\n")
            singles = csv.writer(b, delimiter="\t", lineterminator="\n")
            allrows.writerow(("orthogroup", "taxon", "protein_id"))
            singles.writerow(("taxon", "protein_id"))
            for idx, (taxon, eid) in enumerate(ids):
                allrows.writerow((assigned.get(idx, ""), taxon, eid))
                if idx not in assigned:
                    singles.writerow((taxon, eid))
        if _sha256(search / "search.json") != before:
            raise TwigError("Search receipt changed while clustering")
        _json(
            out / "twig-families.json",
            dict(
                format="twig-families-v1",
                memberships=memberships.name,
                memberships_sha256=_sha256(memberships),
                unassigned_sha256=_sha256(out / "unassigned.tsv"),
                scoring=args.scoring,
                inflation=args.inflation,
                mcl=version,
                threads=args.threads,
                graph_sha256=_sha256(graph),
                search_sha256=before,
                inventory_sha256=source["inventory_sha256"],
                proteins={s["taxon"]: s["digest"] for s in source["samples"]},
                families=len(families),
                assigned=len(assigned),
                unassigned=len(ids) - len(assigned),
            ),
        )
        out.rename(output)
    print(output / "memberships.tsv")
