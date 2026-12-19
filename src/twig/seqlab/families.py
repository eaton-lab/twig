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
from time import monotonic

import numpy as np
from loguru import logger

from twig.seqlab.diamond_pw import _INVENTORY, _hit_index, _json
from twig.seqlab.family_graph import _write_graph
from twig.seqlab.orthogroup_cds import _sha256
from twig.seqlab.protein_identity import (
    _digest_rows,
    _encode,
    _source_id,
    _validate_sample,
)
from twig.utils import TwigError, set_log_level
from twig.utils.provenance_schema import _now
from twig.utils.legacy import DictReader, upgrade_receipt


def _load_search(root):
    receipt = root / "search.json"
    source = upgrade_receipt(json.loads(receipt.read_text()))
    if source["format"] != "twig-search-v1" or not source["within_assembly"]:
        raise TwigError(
            "Families require a complete all-pairs search including within-assembly hits"
        )
    samples = source["assemblies"]
    by_assembly = {}
    for i, s in enumerate(samples):
        _validate_sample(s["assembly"], by_assembly, receipt)
        by_assembly[s["assembly"]] = i
    if len(samples) < 2:
        raise TwigError("Families require at least two assemblies")
    inventory = root / "inventory.tsv"
    if _sha256(inventory) != source["inventory_sha256"]:
        raise TwigError(f"{inventory}: protein inventory checksum mismatch")
    ids = [[] for _ in samples]
    sizes = [[] for _ in samples]
    digests = [[] for _ in samples]
    seen = set()
    with inventory.open(newline="") as stream:
        rows = DictReader(stream, delimiter="\t")
        if tuple(rows.fieldnames or ()) != _INVENTORY:
            raise TwigError(f"{inventory}: invalid columns")
        for row in rows:
            assembly = row["assembly"]
            i = by_assembly.get(assembly)
            eid = row["protein_id"]
            header = row["source_header"].split()
            digest = row["sequence_sha256"]
            if (
                i is None
                or int(row["index"]) != len(ids[i])
                or eid in seen
                or not header
                or row["source_id"] != _source_id(assembly, header[0])
                or eid != f"{assembly}__{_encode(row['source_id'])}"
                or not re.fullmatch("[0-9a-f]{64}", digest)
                or int(row["aa_length"]) < 1
            ):
                raise TwigError(
                    f"{inventory}:{rows.line_num}: invalid or duplicate protein"
                )
            seen.add(eid)
            ids[i].append((assembly, eid))
            sizes[i].append(int(row["aa_length"]))
            digests[i].append((eid, digest))
    for i, s in enumerate(samples):
        if (
            len(ids[i]) != s["count"]
            or not ids[i]
            or _digest_rows(digests[i]) != s["digest"]
        ):
            raise TwigError(
                f"{inventory}: protein inventory mismatch for {s['assembly']}"
            )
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
        Logs progress to stderr and prints the published memberships path to stdout.

    Raises
    ------
    TwigError
        For inconsistent inputs, incomplete output or an invalid configuration.
    """
    started = monotonic()
    started_at = _now()
    set_log_level("INFO")
    search = args.search.resolve()
    logger.info(
        "Starting family inference from {} with output in {}", search, args.output
    )
    lock = search / ".lock"
    try:
        # Readers may compare scoring modes concurrently; a search writer
        # must finish publishing its collection before a reader can use it.
        with lock.open("rb") if lock.exists() else nullcontext() as handle:
            if handle:
                fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
            _cluster(args, search, started_at, started)
    except BlockingIOError as exc:
        raise TwigError(f"Another search is using {search}") from exc
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        raise TwigError(f"Family inference failed: {exc}") from exc


def _cluster(args, search, started_at, started):
    output = args.output.absolute()
    if output.exists() or output.is_symlink():
        raise TwigError(
            f"Output path {output} already exists. Choose a new output directory."
        )
    if not math.isfinite(args.inflation):
        raise TwigError(f"--inflation must be finite (got {args.inflation}).")
    if args.inflation <= 1:
        raise TwigError(f"--inflation must be greater than 1 (got {args.inflation}).")
    if args.threads < 1:
        raise TwigError(f"--threads must be at least 1 (got {args.threads}).")
    logger.info("Verifying DIAMOND search receipt and protein inventory")
    before = _sha256(search / "search.json")
    source, ids, lengths = _load_search(search)
    from twig.seqlab.phases import _pool

    ids, lengths, hit_blocks = _pool(source, ids, lengths)
    if "assembly_identities" in source:
        logger.info(
            "Pooling {} assemblies into {} samples for scoring",
            len(source["assemblies"]),
            len(lengths),
        )
    logger.info(
        "Verified {:,} proteins across {} samples",
        len(ids),
        len(lengths),
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    version = subprocess.check_output([args.mcl, "--version"], text=True).splitlines()[
        0
    ]
    with TemporaryDirectory(dir=output.parent, prefix=".twig-families-") as temp:
        tmp = Path(temp)
        out = tmp / "export"
        out.mkdir()
        graph = _write_graph(
            search, hit_blocks, lengths, args.scoring, args.threads, tmp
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
        logger.info(
            "Running {} (inflation: {:g}, threads: {})",
            version,
            args.inflation,
            args.threads,
        )
        with (out / "mcl.log").open("w") as log:
            status = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        if status.returncode:
            tail = (out / "mcl.log").read_text(errors="replace").splitlines()[-6:]
            raise TwigError(f"MCL exited with {status.returncode}: " + "\n".join(tail))
        logger.info("MCL finished. Validating and exporting family assignments")
        clusters = _read_mcl(result, len(ids))
        families = sorted(
            (c for c in clusters if len(c) > 1), key=lambda c: (-len(c), c[0])
        )
        assigned = {
            idx: f"OG{n}" for n, cluster in enumerate(families, 1) for idx in cluster
        }
        memberships = out / "memberships.tsv"
        with memberships.open("w", newline="") as a, (out / "unassigned.tsv").open(
            "w", newline=""
        ) as b:
            allrows = csv.writer(a, delimiter="\t", lineterminator="\n")
            singles = csv.writer(b, delimiter="\t", lineterminator="\n")
            allrows.writerow(("orthogroup", "assembly", "protein_id"))
            singles.writerow(("assembly", "protein_id"))
            for idx, (assembly, eid) in enumerate(ids):
                allrows.writerow((assigned.get(idx, ""), assembly, eid))
                if idx not in assigned:
                    singles.writerow((assembly, eid))
        if _sha256(search / "search.json") != before:
            raise TwigError("Search receipt changed while clustering")
        _json(
            out / "twig-families.json",
            dict(
                format="twig-families-v1",
                **(
                    {"assembly_identities": source["assembly_identities"]}
                    if "assembly_identities" in source
                    else {}
                ),
                memberships=memberships.name,
                memberships_sha256=_sha256(memberships),
                unassigned_sha256=_sha256(out / "unassigned.tsv"),
                scoring=args.scoring,
                inflation=args.inflation,
                mcl=version,
                threads=args.threads,
                graph_sha256=_sha256(graph),
                search_path=str(search),
                search_sha256=before,
                inventory_sha256=source["inventory_sha256"],
                proteins={s["assembly"]: s["digest"] for s in source["assemblies"]},
                families=len(families),
                assigned=len(assigned),
                unassigned=len(ids) - len(assigned),
                command=getattr(args, "_command", None),
                started_at=started_at,
                elapsed_seconds=round(monotonic() - started, 3),
            ),
        )
        out.rename(output)
    logger.info(
        "Clustering complete: {:,} families, {:,} assigned proteins, {:,} unassigned proteins",
        len(families),
        len(assigned),
        len(ids) - len(assigned),
    )
    logger.info(
        "Wrote memberships.tsv, unassigned.tsv, twig-families.json and mcl.log to {}",
        output,
    )
    print(output / "memberships.tsv")
