"""Resumable all-pairs searches with a frozen protein inventory."""

import csv
import fcntl
import hashlib
import itertools
import json
import math
import re
import shutil
import subprocess
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import ExitStack, contextmanager, nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
from uuid import uuid4

from loguru import logger

from twig.seqlab.orthogroup_cds import _sha256
from twig.seqlab.protein_identity import (
    _digest_rows,
    _namespace_check,
    _protein_records,
    _sample_rows,
    _seq_digest,
)
from twig.utils import TwigError, set_log_level
from twig.utils.scratch import scratch_dir
from twig.utils.provenance_schema import _now
from twig.utils.legacy import DictReader, upgrade_receipt

_INVENTORY = (
    "assembly",
    "index",
    "protein_id",
    "source_id",
    "source_header",
    "aa_length",
    "sequence_sha256",
)


def _json(path, data):
    tmp = path.with_suffix(".pending")
    tmp.write_text(json.dumps(data, sort_keys=True, indent=2) + "\n")
    tmp.replace(path)


def _inputs(args):
    from twig.seqlab.phases import _identity
    from twig.utils.ingested import require_ingested

    if not getattr(args, "check_only", False):
        require_ingested(args.samples, "search")
    rows = list(_sample_rows(args.samples, {"pep"}))
    if missing := [row["assembly"] for row in rows if not row.get("pep")]:
        raise TwigError(
            f"{args.samples}: no pep path for {', '.join(missing)}. "
            "Run twig ingest to derive proteins from the genome and gff."
        )
    args._assemblies = {row["assembly"]: _identity(row) for row in rows if "id" in row}
    return {
        row["assembly"]: (args.samples.parent / row["pep"]).resolve() for row in rows
    }


class _InventoryDigest:
    """Let csv.writer hash exactly the bytes of the UTF-8 inventory without writing a file."""

    def __init__(self):
        self.hash = hashlib.sha256()

    def write(self, text):
        self.hash.update(text.encode("utf-8"))
        return len(text)


def _inventory(paths, dest=None, *, ordered=None, digest_stream=None):
    """Freeze the exact sequences searched. Numeric FASTA IDs are local to one sample."""

    samples = []
    with ExitStack() as stack:
        stream = digest_stream
        if dest:
            stream = stack.enter_context(
                (dest / "inventory.tsv").open("w", encoding="utf-8", newline="")
            )
        if stream is not None:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(_INVENTORY)
        check_namespace = _namespace_check(paths)
        for i, (assembly, path) in enumerate(paths.items()):
            if not path.is_file():
                raise TwigError(f"{assembly}: missing PEP FASTA {path}")
            records = []
            total = 0
            order = hashlib.sha256()
            fasta_file = (dest / f"sample{i}.fa").open("w") if dest else nullcontext()
            with fasta_file as fasta:
                for j, (protein, source, header, seq) in enumerate(
                    _protein_records(assembly, path)
                ):
                    check_namespace(assembly, protein)
                    digest = _seq_digest(seq)
                    records.append((protein, digest))
                    order.update(f"{protein}\t{digest}\n".encode())
                    total += len(seq)
                    if stream is not None:
                        writer.writerow(
                            (assembly, j, protein, source, header, len(seq), digest)
                        )
                    if fasta is not None:
                        fasta.write(f">{j}\n{seq.upper()}\n")
            if ordered is not None:
                ordered[assembly] = order.hexdigest()
            samples.append(
                dict(
                    assembly=assembly,
                    count=len(records),
                    residues=total,
                    digest=_digest_rows(records),
                )
            )
            if (i + 1) % 10 == 0 and i + 1 < len(paths):
                logger.info("Inventoried {}/{} assemblies", i + 1, len(paths))
    return samples


def _hit_index(source):
    """Validate directed pair completeness and keep hit paths inside the search."""
    n = len(source["assemblies"])
    expected = {
        (i, j)
        for i in range(n)
        for j in range(n)
        if source["within_assembly"] or i != j
    }
    hits = {}
    for record in source["hits"]:
        i, j = record["query"], record["target"]
        if (i, j) not in expected or record["path"] != f"hits-{i}-{j}.tsv.gz":
            raise TwigError("Unexpected or duplicate search pair")
        expected.remove((i, j))
        hits[i, j] = record
    if expected:
        raise TwigError(f"Missing {len(expected)} search pairs")
    return hits


def _settings(config):
    keys = [
        "format",
        "diamond",
        "sensitivity",
        "within_assembly",
        "min_score",
        "max_targets",
    ]
    if config["min_score"] is None:
        keys.append("evalue")
    return {k: config[k] for k in keys}


def _pair_key(query_order, target_order, settings):
    # The order digests already include each assembly-scoped ID and its protein
    # SHA. The hashed setting keeps its original name so pair results from
    # searches written before the rename still match.
    hashed = {
        ("within_sample" if k == "within_assembly" else k): v
        for k, v in settings.items()
    }
    payload = json.dumps([query_order, target_order, hashed], sort_keys=True)
    return hashlib.sha256(payload.encode()).hexdigest()


def _extension(parent, config, ordered):
    """Match indices by assembly and prove each old numeric FASTA still has the same order."""
    receipt = parent / "search.json"
    if not receipt.is_file():
        raise TwigError(f"{parent}: missing completed search.json")
    source = upgrade_receipt(json.loads(receipt.read_text()))
    for key, value in _settings(config).items():
        if source[key] != value:
            raise TwigError(f"Cannot extend: {key} differs from the parent search")
    inventory = parent / "inventory.tsv"
    if _sha256(inventory) != source["inventory_sha256"]:
        raise TwigError(f"{inventory}: parent inventory checksum mismatch")
    old = [s["assembly"] for s in source["assemblies"]]
    indices = {s["assembly"]: i for i, s in enumerate(config["assemblies"])}
    # A sequence digest cannot detect a reassigned phase or a different specimen.
    for sample, identity in source.get("assembly_identities", {}).items():
        if config.get("assembly_identities", {}).get(sample) != identity:
            raise TwigError(f"Cannot extend: identity changed for assembly {sample}")
    missing = set(old) - indices.keys()
    if missing or len(set(old)) != len(old):
        raise TwigError(
            f"Extension requires every original assembly exactly once. Missing: {sorted(missing)}"
        )
    # Legacy v1 sample digests are sorted by ID. Read the pinned ordered inventory
    # as well: hit 0 must still address the same protein even after a FASTA reorder.
    orders = {t: hashlib.sha256() for t in old}
    counts = dict.fromkeys(old, 0)
    with inventory.open(newline="") as handle:
        for row in DictReader(handle, delimiter="\t"):
            assembly = row["assembly"]
            if assembly not in counts or int(row["index"]) != counts[assembly]:
                raise TwigError(f"{inventory}: invalid protein index for {assembly}")
            orders[assembly].update(
                f"{row['protein_id']}\t{row['sequence_sha256']}\n".encode()
            )
            counts[assembly] += 1
    for s in source["assemblies"]:
        assembly = s["assembly"]
        if (
            orders[assembly].hexdigest() != ordered[assembly]
            or counts[assembly] != s["count"]
            or s["digest"] != config["assemblies"][indices[assembly]]["digest"]
        ):
            raise TwigError(
                f"{assembly}: protein IDs, sequences or FASTA order changed; start a fresh search"
            )
    if len(old) == len(indices):
        raise TwigError("--extend-from needs at least one additional assembly")
    inherited = {}
    for (i, j), record in _hit_index(source).items():
        if "search_key" in record and record["search_key"] != _pair_key(
            ordered[old[i]], ordered[old[j]], _settings(config)
        ):
            raise TwigError(
                f"Parent pair {old[i]} -> {old[j]} has a mismatched search key"
            )
        inherited[indices[old[i]], indices[old[j]]] = record
    return old, inherited


def _local_pair(root, i, j, key, sealed, *, verify_bytes=True):
    name = f"hits-{i}-{j}.tsv.gz"
    output, receipt = root / name, root / f"pair-{i}-{j}.json"
    if receipt.is_file() and output.is_file():
        try:
            record = json.loads(receipt.read_text())
        except (UnicodeDecodeError, ValueError):
            return None
        # Status checks only the receipts and existence of the hit tables.
        digest = record.get("sha256") if isinstance(record, dict) else None
        if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
            return None
        if verify_bytes and _sha256(output) != digest:
            return None
        expected = dict(query=i, target=j, path=name, sha256=digest)
        # Upgrade old receipts only when the complete v1 search also vouches for them.
        upgraded = dict(**expected, search_key=key)
        if record == upgraded or (
            record == expected and sealed in (expected, upgraded)
        ):
            return upgraded
    return None


def _databases(args, dbdir, binary, stage, version, targets):
    from twig.seqlab.diamond_bl import call_diamond_makedb

    dbdir.mkdir(exist_ok=True, parents=True)
    logger.info("Preparing {} DIAMOND databases in {}", len(targets), dbdir)
    dbs = {}
    builds = 0
    for i in sorted(targets):
        fasta = stage / f"sample{i}.fa"
        key = hashlib.sha256((version + _sha256(fasta)).encode()).hexdigest()
        db = dbdir / f"{key}.dmnd"
        pin = db.with_suffix(".sha256")
        # Distinct search directories may share --dbdir. Publish a database
        # and its checksum under one key-specific lock even during forced rebuilds.
        with db.with_suffix(".lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if args.force or not (
                db.is_file()
                and pin.is_file()
                and _sha256(db) == pin.read_text().strip()
            ):
                with TemporaryDirectory(dir=dbdir) as tmp:
                    built = call_diamond_makedb(
                        binary, fasta, Path(tmp) / "db", args.threads, []
                    )
                    digest = _sha256(built)
                    built.replace(db)
                    tag = Path(tmp) / "digest"
                    tag.write_text(digest)
                    tag.replace(pin)
                builds += 1
        dbs[i] = db
        if len(dbs) % 10 == 0 and len(dbs) < len(targets):
            logger.info("Ready: {}/{} DIAMOND databases", len(dbs), len(targets))
    logger.info(
        "DIAMOND databases ready: {} built, {} reused", builds, len(dbs) - builds
    )
    return dbs


# A DIAMOND search that uses no CPU for this long is treated as hung. DIAMOND
# 2.1.x can deadlock nondeterministically mid-search (bbuchfink/diamond#732);
# a retry of the same pair normally completes.
STALL_MINUTES = 30
STALL_RETRIES = 2
_POLL_SECONDS = 60


class DiamondStalled(subprocess.CalledProcessError):
    """DIAMOND made no CPU progress within the stall limit on every attempt."""

    def __str__(self):
        return (
            f"DIAMOND used no CPU for {self.output} minutes on each of "
            f"{self.stderr} attempts and was stopped"
        )


def _cpu_ticks(pid):
    """Return user+system CPU ticks of a process and its reaped children."""
    try:
        fields = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
    except (OSError, IndexError):
        return None
    # After the command name: field 14-17 of stat are utime, stime, cutime,
    # cstime, i.e. indices 11-14 once pid and comm are removed.
    return sum(int(v) for v in fields[11:15])


def _watch(proc, limit_seconds, poll=_POLL_SECONDS):
    """Wait for ``proc``; kill it and return False if its CPU time stops rising."""
    last = _cpu_ticks(proc.pid)
    quiet_since = monotonic()
    while True:
        try:
            proc.wait(timeout=poll)
            return True
        except subprocess.TimeoutExpired:
            pass
        ticks = _cpu_ticks(proc.pid)
        # Unknown CPU time (no /proc) never counts as a stall.
        if ticks is None or last is None or ticks > last:
            last, quiet_since = ticks, monotonic()
        elif monotonic() - quiet_since >= limit_seconds:
            proc.kill()
            proc.wait()
            return False


def _blast_pair(binary, query, database, output, args):
    cmd = [
        str(binary),
        "blastp",
        "--more-sensitive",
        "--ignore-warnings",
        "--quiet",
        "--compress",
        "1",
        "--query",
        str(query),
        "--db",
        str(database),
        "--out",
        str(output),
        "--threads",
        str(args.threads),
        # DIAMOND otherwise writes its scratch files beside --out. On NFS-backed
        # project folders those writes stalled whole Slurm arrays, so send them
        # to the run's scratch directory (see twig.utils.scratch).
        "--tmpdir",
        str(args.scratch),
        "--outfmt",
        "6",
        "qseqid",
        "sseqid",
        "bitscore",
    ]
    if args.max_target_seqs is not None:
        cmd += ["--max-target-seqs", str(args.max_target_seqs)]
    cmd += (
        ["--evalue", str(args.evalue)]
        if args.min_bitscore is None
        else ["--min-score", str(args.min_bitscore)]
    )
    stall = getattr(args, "stall_minutes", STALL_MINUTES)
    attempts = 1 + STALL_RETRIES if stall else 1
    for attempt in range(1, attempts + 1):
        proc = subprocess.Popen(cmd, pass_fds=getattr(args, "worker_fds", ()))
        finished = _watch(proc, stall * 60) if stall else proc.wait() is not None
        if finished:
            if proc.returncode:
                raise subprocess.CalledProcessError(proc.returncode, cmd)
            return
        Path(output).unlink(missing_ok=True)
        logger.warning(
            "DIAMOND used no CPU for {} minutes on {} vs {} (attempt {} of {}); "
            "stopped it{}",
            stall,
            Path(query).name,
            Path(database).name,
            attempt,
            attempts,
            " and retrying" if attempt < attempts else "",
        )
    raise DiamondStalled(-9, cmd, output=stall, stderr=attempts)


def _run_pairs(run_pair, pairs, samples, jobs):
    """Collect durable pair results and report progress even during long searches."""
    results = {}
    total = len(pairs)
    step = max(1, (total + 9) // 10)
    next_count = 1
    next_time = monotonic() + 60
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(run_pair, pair): pair for pair in pairs}
        try:
            while futures:
                finished, _ = wait(
                    futures,
                    timeout=max(0, next_time - monotonic()),
                    return_when=FIRST_COMPLETED,
                )
                for future in finished:
                    i, j = pair = futures.pop(future)
                    try:
                        results[pair] = future.result()
                    except (OSError, subprocess.CalledProcessError) as exc:
                        query, target = samples[i]["assembly"], samples[j]["assembly"]
                        raise TwigError(
                            f"DIAMOND pair {query} -> {target} failed: {exc}"
                        ) from exc
                count = len(results)
                if not futures or count >= next_count or monotonic() >= next_time:
                    logger.info("DIAMOND pairs completed: {}/{}", count, total)
                    next_count = count + step
                    next_time = monotonic() + 60
        finally:
            # Preserve completed receipts and stop queued work if a pair fails.
            for future in futures:
                future.cancel()
    return results


def _search_config(args, version, samples, inventory_hash):
    return dict(
        format="twig-search-v1",
        **(
            {"assembly_identities": args._assemblies}
            if getattr(args, "_assemblies", None)
            else {}
        ),
        assemblies=samples,
        inventory_sha256=inventory_hash,
        diamond=version,
        sensitivity="more-sensitive",
        evalue=args.evalue,
        min_score=args.min_bitscore,
        max_targets=args.max_target_seqs,
        within_assembly=not args.no_self,
    )


def _search(
    args, root, binary, stage, samples, paths, ordered, inventory_hash, attempt, started
):
    version = subprocess.check_output([str(binary), "version"], text=True).strip()
    config = _search_config(args, version, samples, inventory_hash)
    cutoff = (
        f"E-value <= {args.evalue:g}"
        if args.min_bitscore is None
        else f"bit score >= {args.min_bitscore:g}"
    )
    limit = {None: "DIAMOND default", 0: "unlimited"}.get(
        args.max_target_seqs, args.max_target_seqs
    )
    logger.info(
        "Using {} with blastp --more-sensitive, {} and target limit {} per query",
        version,
        cutoff,
        limit,
    )
    old, inherited = [], {}
    parent = args.extend_from
    if parent:
        logger.info("Checking for reusable pairs in {}", parent)
        old, inherited = _extension(parent, config, ordered)
        config["extended_from"] = {
            "path": str(parent),
            "sha256": _sha256(parent / "search.json"),
        }
    spec = root / "parameters.json"
    if spec.exists() and upgrade_receipt(json.loads(spec.read_text())) != config:
        raise TwigError(
            f"{root}: inputs or search settings changed; choose a new search directory"
        )
    pairs = [
        (i, j)
        for i, j in itertools.product(range(len(samples)), repeat=2)
        if i != j or not args.no_self
    ]
    pairs.sort(key=lambda ij: -samples[ij[0]]["residues"] * samples[ij[1]]["residues"])
    sealed = None
    receipt = root / "search.json"
    if receipt.exists():
        previous = upgrade_receipt(json.loads(receipt.read_text()))
        if all(previous.get(k) == v for k, v in config.items()):
            sealed = _hit_index(previous)
    settings = _settings(config)
    keys = {
        (i, j): _pair_key(
            ordered[samples[i]["assembly"]], ordered[samples[j]["assembly"]], settings
        )
        for i, j in pairs
    }
    if spec.exists():
        logger.info("Verifying existing pair results in {}", root)
    done = {}
    for i, j in pairs:
        hit = _local_pair(root, i, j, keys[i, j], (sealed or {}).get((i, j)))
        if hit:
            done[i, j] = hit
    reuse = [k for k in pairs if k in inherited and k not in done]
    pending = [k for k in pairs if k not in done and k not in inherited]
    if args.plan:
        for key in reuse:
            rec = inherited[key]
            if _sha256(parent / rec["path"]) != rec["sha256"]:
                raise TwigError(f"{parent / rec['path']}: parent hit checksum mismatch")
        existing = old if parent else list(paths) if spec.exists() else []
        print("Existing assemblies:", ", ".join(existing) or "(none)")
        print(
            "New assemblies:",
            ", ".join(t for t in paths if t not in existing) or "(none)",
        )
        print(
            f"Pairs: {len(pairs)} total; {len(done)} verified in output; {len(reuse)} from parent; {len(pending)} to search"
        )
        print(
            f"Resources: {args.jobs} jobs x {args.threads} threads (limit {args.jobs * args.threads})"
        )
        return
    logger.info(
        "{} directed pairs: {} verified in output, {} from parent, {} to search",
        len(pairs),
        len(done),
        len(reuse),
        len(pending),
    )
    counts = {
        "total": len(pairs),
        "verified_at_start": len(done),
        "available_from_parent": len(reuse),
        "pending_at_start": len(pending),
        "copied": 0,
        "searched": 0,
    }
    attempt["pairs"] = counts
    inventory = root / "inventory.tsv"
    # Legacy seals can omit the search key. Compare their recorded hits
    # against the verified results without rewriting an otherwise valid seal.
    keep_receipt = (
        sealed is not None
        and len(done) == len(pairs)
        and all(
            all(result.get(field) == value for field, value in sealed[pair].items())
            for pair, result in done.items()
        )
        and inventory.is_file()
        and _sha256(inventory) == inventory_hash
    )
    if keep_receipt and not args.force:
        attempt["status"] = "verified"
        logger.info(
            "Search already complete: {} directed pairs verified in {}", len(done), root
        )
        print(receipt)
        return

    # Publish initial settings via the attempt scratch directory so an
    # interruption before the first publish never leaves root-level temp files.
    if not spec.exists():
        _json(stage / spec.name, config)
        (stage / spec.name).replace(spec)
    if not keep_receipt:
        receipt.unlink(missing_ok=True)
        (stage / inventory.name).replace(inventory)
    # Copy as independent files: later damage or repair in the child must never
    # alter an archived parent's hits. Publish only after hashing the copied bytes.
    if reuse:
        logger.info("Copying {} verified pair results from {}", len(reuse), parent)
    for i, j in reuse:
        rec = inherited[i, j]
        name = f"hits-{i}-{j}.tsv.gz"
        tmp = stage / name
        shutil.copyfile(parent / rec["path"], tmp)
        if _sha256(tmp) != rec["sha256"]:
            raise TwigError(f"{parent / rec['path']}: parent hit checksum mismatch")
        tmp.replace(root / name)
        done[i, j] = dict(
            query=i, target=j, path=name, sha256=rec["sha256"], search_key=keys[i, j]
        )
        _json(root / f"pair-{i}-{j}.json", done[i, j])
        counts["copied"] += 1
    if pending or args.force:
        dbs = _databases(
            args,
            args.dbdir or root / "databases",
            binary,
            stage,
            version,
            set(range(len(samples))) if args.force else {j for _, j in pending},
        )

        searched = []

        def run_pair(pair):
            i, j = pair
            name = f"hits-{i}-{j}.tsv.gz"
            tmp = stage / name
            _blast_pair(binary, stage / f"sample{i}.fa", dbs[j], tmp, args)
            record = dict(
                query=i, target=j, path=name, sha256=_sha256(tmp), search_key=keys[i, j]
            )
            tmp.replace(root / name)
            _json(root / f"pair-{i}-{j}.json", record)
            searched.append(pair)
            return record

        if pending:
            logger.info(
                "Running {} DIAMOND pairs with {} jobs and {} threads per job",
                len(pending),
                args.jobs,
                args.threads,
            )
            try:
                with scratch_dir(
                    getattr(args, "tmpdir", None), command="diamond-pw"
                ) as chosen:
                    args.scratch = chosen.run
                    attempt["scratch"] = chosen.receipt()
                    done.update(_run_pairs(run_pair, pending, samples, args.jobs))
            finally:
                counts["searched"] = len(searched)
    if not keep_receipt:
        _json(
            receipt,
            dict(
                **config,
                hits=[done[k] for k in pairs],
                sources={t: str(p) for t, p in paths.items()},
                sample_manifest=str(args.samples.resolve()),
                command=attempt["command"],
                started_at=attempt["started_at"],
                elapsed_seconds=round(monotonic() - started, 3),
                attempt_id=attempt["attempt_id"],
                scratch=attempt.get("scratch"),
            ),
        )
    attempt["status"] = "verified" if keep_receipt else "completed"
    logger.info("Search complete: {} directed pairs verified in {}", len(done), root)
    print(receipt)


@contextmanager
def _lock(root, exclusive):
    """Protect the parent and destination independently during publication."""
    lock = root / ".lock"
    if not exclusive and not lock.exists():
        yield
        return
    with lock.open("a" if exclusive else "rb") as handle:
        try:
            fcntl.flock(
                handle, (fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH) | fcntl.LOCK_NB
            )
        except BlockingIOError as exc:
            raise TwigError(f"Another search is using {root}") from exc
        yield


@contextmanager
def _attempt(root, args, started_at, started):
    """Record one writer invocation and keep its scratch recoverable."""
    history = root / "attempts"
    if history.is_symlink():
        raise TwigError(f"Search attempt history must be a real directory: {history}")
    history.mkdir(exist_ok=True)
    schema = "twig-search-attempt-v1"
    attempt_id = uuid4().hex
    path = history / f"{attempt_id}.json"
    stage = history / f"{attempt_id}.work"
    record = {
        "format": schema,
        "attempt_id": attempt_id,
        "command": getattr(args, "_command", None),
        "started_at": started_at,
        "finished_at": None,
        "elapsed_seconds": None,
        "status": "running",
        "jobs": args.jobs,
        "threads": args.threads,
    }
    _json(path, record)
    try:
        # The destination writer lock excludes earlier invocations.
        # Reconcile their start records and clean only their own scratch.
        for previous_path in history.glob("*.json"):
            if previous_path == path or previous_path.is_symlink():
                continue
            try:
                previous = json.loads(previous_path.read_text())
            except (OSError, ValueError) as exc:
                logger.warning(
                    "Could not read attempt history {}: {}", previous_path, exc
                )
                continue
            if (
                not isinstance(previous, dict)
                or previous.get("format") != schema
                or previous.get("attempt_id") != previous_path.stem
            ):
                continue
            if previous.get("status") == "running":
                previous["status"] = "interrupted"
                _json(previous_path, previous)
            stale = previous_path.with_suffix(".work")
            if stale.is_dir() and not stale.is_symlink():
                shutil.rmtree(stale)
        stage.mkdir()
        yield record, stage
    except KeyboardInterrupt:
        record["status"] = "interrupted"
        raise
    except Exception:
        record["status"] = "failed"
        raise
    finally:
        record["finished_at"] = _now()
        record["elapsed_seconds"] = round(monotonic() - started, 3)
        _json(path, record)
        if stage.is_dir():
            shutil.rmtree(stage)


def run_diamond_pw(args):
    """Validate proteins, then run or resume directed DIAMOND searches.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed diamond-pw arguments.

    Returns
    -------
    None
        Prints the inventory summary or completed search receipt.

    Raises
    ------
    TwigError
        For invalid identities, settings or incompatible existing work.
    """
    started = monotonic()
    started_at = _now()
    set_log_level("INFO")
    try:
        _run_search(args, started_at, started)
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        subprocess.CalledProcessError,
    ) as exc:
        raise TwigError(f"DIAMOND search failed: {exc}") from exc


def _run_search(args, started_at, started):
    slurm_init = getattr(args, "slurm_init", None)
    batch = getattr(args, "batch", None)
    finalize = getattr(args, "finalize", False)
    status = getattr(args, "status", False)
    if batch is not None or finalize or status:
        from twig.seqlab.diamond_slurm import _diamond_batch

        if args.samples is not None or args.extend_from or args.force:
            raise TwigError(
                "Slurm workers, status and finalization use the initialized project"
            )
        return _diamond_batch(args)
    if args.samples is None:
        raise TwigError("Supply a sample manifest with -i")
    if (args.outdir / "slurm-plan.json").is_file():
        raise TwigError("Use -o with --batch to run an initialized Slurm search")
    if args.check_only:
        logger.warning(
            "--check-only is deprecated: twig ingest now runs these checks and "
            "more. It will be removed in a later release."
        )
        logger.info("Checking DIAMOND inputs from {}", args.samples)
    elif args.plan:
        logger.info("Planning DIAMOND search from {} in {}", args.samples, args.outdir)
    else:
        logger.info("Starting DIAMOND search from {} in {}", args.samples, args.outdir)
    if args.extend_from and args.check_only:
        raise TwigError("Use --plan to check an extension")
    if args.check_only:
        samples = _inventory(_inputs(args))
        for sample in samples:
            print(sample["assembly"], sample["count"], sample["digest"], sep="\t")
        logger.info("Protein identity check complete: {} assemblies", len(samples))
        return
    if (
        min(args.jobs, args.threads) < 1
        or not math.isfinite(args.evalue)
        or args.evalue <= 0
        or (
            args.min_bitscore is not None
            and (not math.isfinite(args.min_bitscore) or args.min_bitscore < 0)
        )
        or (args.max_target_seqs is not None and args.max_target_seqs < 0)
        or getattr(args, "stall_minutes", STALL_MINUTES) < 0
    ):
        raise TwigError("Invalid DIAMOND resource or scoring setting")
    if slurm_init is not None:
        from twig.seqlab.diamond_slurm import _initialize_diamond

        if args.force:
            raise TwigError("--force applies to single-node database rebuilds")
        if getattr(args, "batches", None) is not None and args.batches < 1:
            raise TwigError("DIAMOND batch count must be positive")
        return _initialize_diamond(args)
    if getattr(args, "batches", None) is not None:
        raise TwigError("--batches requires --slurm-init")
    root = args.outdir.resolve()
    with ExitStack() as stack:
        if args.extend_from:
            parent = args.extend_from.resolve()
            if root == parent or root in parent.parents or parent in root.parents:
                raise TwigError(
                    "Parent and destination must be separate search directories"
                )
            if args.dbdir and args.dbdir.resolve().is_relative_to(parent):
                raise TwigError(
                    "The child database cache must be outside the parent search"
                )
            args.extend_from = parent
            stack.enter_context(_lock(parent, exclusive=False))
        if not args.plan:
            root.mkdir(parents=True, exist_ok=True)
        stack.enter_context(_lock(root, exclusive=not args.plan))
        if (
            root.exists()
            and not (root / "parameters.json").exists()
            and set(root.iterdir()) - {root / ".lock", root / "attempts"}
        ):
            raise TwigError(f"Unrecognized nonempty search directory: {root}")
        stage = attempt = None
        if not args.plan:
            attempt, stage = stack.enter_context(
                _attempt(root, args, started_at, started)
            )
        paths = _inputs(args)
        ordered = {}
        logger.info("Inventorying protein FASTAs for {} assemblies", len(paths))
        if args.plan:
            stream = _InventoryDigest()
            samples = _inventory(paths, ordered=ordered, digest_stream=stream)
            inventory_hash = stream.hash.hexdigest()
        else:
            samples = _inventory(paths, stage, ordered=ordered)
            inventory_hash = _sha256(stage / "inventory.tsv")
        logger.info(
            "Inventoried {} assemblies and {:,} proteins",
            len(samples),
            sum(sample["count"] for sample in samples),
        )
        from twig.seqlab.diamond_bl import resolve_diamond_binary

        binary = resolve_diamond_binary(args.binary)
        _search(
            args,
            root,
            binary,
            stage,
            samples,
            paths,
            ordered,
            inventory_hash,
            attempt,
            started,
        )
