"""Resumable all-pairs searches with a frozen protein inventory."""

import csv
import fcntl
import hashlib
import itertools
import json
import math
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, contextmanager, nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.seqlab.diamond_bl import call_diamond_makedb, resolve_diamond_binary
from twig.seqlab.orthogroup_cds import _sha256
from twig.seqlab.protein_identity import (
    _digest_rows,
    _namespace_check,
    _protein_records,
    _sample_rows,
    _seq_digest,
)
from twig.utils.exceptions import TwigError

_INVENTORY = (
    "taxon",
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
    return {
        row["taxon"]: (args.samples.parent / row["pep"]).resolve()
        for row in _sample_rows(args.samples, {"pep"})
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
        for i, (taxon, path) in enumerate(paths.items()):
            if not path.is_file():
                raise TwigError(f"{taxon}: missing PEP FASTA {path}")
            records = []
            total = 0
            order = hashlib.sha256()
            fasta_file = (dest / f"sample{i}.fa").open("w") if dest else nullcontext()
            with fasta_file as fasta:
                for j, (protein, source, header, seq) in enumerate(
                    _protein_records(taxon, path)
                ):
                    check_namespace(taxon, protein)
                    digest = _seq_digest(seq)
                    records.append((protein, digest))
                    order.update(f"{protein}\t{digest}\n".encode())
                    total += len(seq)
                    if stream is not None:
                        writer.writerow(
                            (taxon, j, protein, source, header, len(seq), digest)
                        )
                    if fasta is not None:
                        fasta.write(f">{j}\n{seq.upper()}\n")
            if ordered is not None:
                ordered[taxon] = order.hexdigest()
            samples.append(
                dict(
                    taxon=taxon,
                    count=len(records),
                    residues=total,
                    digest=_digest_rows(records),
                )
            )
    return samples


def _hit_index(source):
    """Validate directed pair completeness and keep hit paths inside the search."""
    n = len(source["samples"])
    expected = {
        (i, j) for i in range(n) for j in range(n) if source["within_sample"] or i != j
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
        "within_sample",
        "min_score",
        "max_targets",
    ]
    if config["min_score"] is None:
        keys.append("evalue")
    return {k: config[k] for k in keys}


def _pair_key(query_order, target_order, settings):
    # The order digests already include each sample-scoped ID and its protein SHA.
    payload = json.dumps([query_order, target_order, settings], sort_keys=True)
    return hashlib.sha256(payload.encode()).hexdigest()


def _extension(parent, config, ordered):
    """Match indices by taxon and prove each old numeric FASTA still has the same order."""
    receipt = parent / "search.json"
    if not receipt.is_file():
        raise TwigError(f"{parent}: missing completed search.json")
    source = json.loads(receipt.read_text())
    for key, value in _settings(config).items():
        if source[key] != value:
            raise TwigError(f"Cannot extend: {key} differs from the parent search")
    inventory = parent / "inventory.tsv"
    if _sha256(inventory) != source["inventory_sha256"]:
        raise TwigError(f"{inventory}: parent inventory checksum mismatch")
    old = [s["taxon"] for s in source["samples"]]
    indices = {s["taxon"]: i for i, s in enumerate(config["samples"])}
    missing = set(old) - indices.keys()
    if missing or len(set(old)) != len(old):
        raise TwigError(
            f"Extension requires every original taxon exactly once. Missing: {sorted(missing)}"
        )
    # Legacy v1 sample digests are sorted by ID. Read the pinned ordered inventory
    # as well: hit 0 must still address the same protein even after a FASTA reorder.
    orders = {t: hashlib.sha256() for t in old}
    counts = dict.fromkeys(old, 0)
    with inventory.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            taxon = row["taxon"]
            if taxon not in counts or int(row["index"]) != counts[taxon]:
                raise TwigError(f"{inventory}: invalid protein index for {taxon}")
            orders[taxon].update(
                f"{row['protein_id']}\t{row['sequence_sha256']}\n".encode()
            )
            counts[taxon] += 1
    for s in source["samples"]:
        taxon = s["taxon"]
        if (
            orders[taxon].hexdigest() != ordered[taxon]
            or counts[taxon] != s["count"]
            or s["digest"] != config["samples"][indices[taxon]]["digest"]
        ):
            raise TwigError(
                f"{taxon}: protein IDs, sequences or FASTA order changed; start a fresh search"
            )
    if len(old) == len(indices):
        raise TwigError("--extend-from needs at least one additional taxon")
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


def _local_pair(root, i, j, key, sealed):
    name = f"hits-{i}-{j}.tsv.gz"
    output, receipt = root / name, root / f"pair-{i}-{j}.json"
    if receipt.is_file() and output.is_file():
        try:
            record = json.loads(receipt.read_text())
        except (UnicodeDecodeError, ValueError):
            return None
        expected = dict(query=i, target=j, path=name, sha256=_sha256(output))
        # Upgrade old receipts only when the complete v1 search also vouches for them.
        upgraded = dict(**expected, search_key=key)
        if record == upgraded or (
            record == expected and sealed in (expected, upgraded)
        ):
            return upgraded
    return None


def _databases(args, dbdir, binary, stage, version, targets):
    dbdir.mkdir(exist_ok=True, parents=True)
    dbs = {}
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
        dbs[i] = db
    return dbs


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
    subprocess.run(cmd, check=True)


def _search(args, root, binary, stage, samples, paths, ordered, inventory_hash):
    version = subprocess.check_output([str(binary), "version"], text=True).strip()
    config = dict(
        format="twig-search-v1",
        samples=samples,
        inventory_sha256=inventory_hash,
        diamond=version,
        sensitivity="more-sensitive",
        evalue=args.evalue,
        min_score=args.min_bitscore,
        max_targets=args.max_target_seqs,
        within_sample=not args.no_self,
    )
    old, inherited = [], {}
    parent = args.extend_from
    if parent:
        old, inherited = _extension(parent, config, ordered)
        config["extended_from"] = {
            "path": str(parent),
            "sha256": _sha256(parent / "search.json"),
        }
    spec = root / "parameters.json"
    if spec.exists() and json.loads(spec.read_text()) != config:
        raise TwigError(
            f"{root}: inputs or search settings changed; choose a new search directory"
        )
    if (
        root.exists()
        and not spec.exists()
        and set(root.iterdir()) - {stage, root / ".lock"}
    ):
        raise TwigError(f"Unrecognized nonempty search directory: {root}")
    pairs = [
        (i, j)
        for i, j in itertools.product(range(len(samples)), repeat=2)
        if i != j or not args.no_self
    ]
    pairs.sort(key=lambda ij: -samples[ij[0]]["residues"] * samples[ij[1]]["residues"])
    sealed = {}
    completed = root / "search.json"
    if completed.exists():
        previous = json.loads(completed.read_text())
        if all(previous.get(k) == v for k, v in config.items()):
            sealed = _hit_index(previous)
    settings = _settings(config)
    keys = {
        (i, j): _pair_key(
            ordered[samples[i]["taxon"]], ordered[samples[j]["taxon"]], settings
        )
        for i, j in pairs
    }
    done = {}
    for i, j in pairs:
        hit = _local_pair(root, i, j, keys[i, j], sealed.get((i, j)))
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
        print("Existing taxa:", ", ".join(existing) or "(none)")
        print("New taxa:", ", ".join(t for t in paths if t not in existing) or "(none)")
        print(
            f"Pairs: {len(pairs)} total; {len(done)} verified in output; {len(reuse)} from parent; {len(pending)} to search"
        )
        print(
            f"Resources: {args.jobs} jobs x {args.threads} threads (limit {args.jobs * args.threads})"
        )
        return
    _json(spec, config)
    (stage / "inventory.tsv").replace(root / "inventory.tsv")
    if pending or reuse:
        (root / "search.json").unlink(missing_ok=True)
    # Copy as independent files: later damage or repair in the child must never
    # alter an archived parent's hits. Publish only after hashing the copied bytes.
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
    if pending or args.force:
        dbs = _databases(
            args,
            args.dbdir or root / "databases",
            binary,
            stage,
            version,
            set(range(len(samples))) if args.force else {j for _, j in pending},
        )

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
            return record

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            done.update(zip(pending, pool.map(run_pair, pending)))
    _json(
        root / "search.json",
        dict(
            **config,
            hits=[done[k] for k in pairs],
            sources={t: str(p) for t, p in paths.items()},
            sample_manifest=str(args.samples.resolve()),
        ),
    )
    print(root / "search.json")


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
    try:
        _run_search(args)
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        subprocess.CalledProcessError,
    ) as exc:
        raise TwigError(f"DIAMOND search failed: {exc}") from exc


def _run_search(args):
    if args.extend_from and args.check_only:
        raise TwigError("Use --plan to check an extension")
    paths = _inputs(args)
    if args.check_only:
        for sample in _inventory(paths):
            print(sample["taxon"], sample["count"], sample["digest"], sep="\t")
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
    ):
        raise TwigError("Invalid DIAMOND resource or scoring setting")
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
        ordered = {}
        if args.plan:
            stage = None
            stream = _InventoryDigest()
            samples = _inventory(paths, ordered=ordered, digest_stream=stream)
            inventory_hash = stream.hash.hexdigest()
        else:
            stage = Path(stack.enter_context(TemporaryDirectory(dir=root)))
            samples = _inventory(paths, stage, ordered=ordered)
            inventory_hash = _sha256(stage / "inventory.tsv")
        binary = resolve_diamond_binary(args.binary)
        _search(args, root, binary, stage, samples, paths, ordered, inventory_hash)
