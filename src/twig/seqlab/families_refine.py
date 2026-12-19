"""Calibrate inflation on one immutable Twig graph, retaining the baseline."""

import fcntl
import json
import math
import shutil
import subprocess
from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np
from loguru import logger

from twig.seqlab.diamond_pw import _json
from twig.seqlab.families import _load_search, _read_mcl
from twig.seqlab.family_context import _checked
from twig.seqlab.family_graph import _write_graph
from twig.seqlab.phases import _pool, _assembly_map
from twig.utils import TwigError, set_log_level
from twig.utils.provenance_schema import _now, digest_file
from twig.utils.legacy import DictReader, upgrade_receipt


def _baseline(path, ids):
    """Canonicalize groups by their first protein, keeping singleton IDs distinct."""
    labels = np.empty(len(ids), dtype=np.int32)
    groups = []
    first = {}
    with path.open() as f:
        for i, (row, pair) in enumerate(
            zip(DictReader(f, delimiter="\t"), ids, strict=True)
        ):
            if (row["assembly"], row["protein_id"]) != pair:
                raise TwigError(
                    "Membership order or protein IDs differ from the search"
                )
            name = row["orthogroup"]
            groups.append(name)
            labels[i] = first.setdefault(name, i) if name else i
    return labels, groups


def _cache(path, receipt, n):
    if not path:
        return {}
    data = json.loads((path / "results.json").read_text())
    if (data["graph"], data["members"], data["version"], data["n"]) != (
        receipt["graph_sha256"],
        receipt["memberships_sha256"],
        receipt["mcl"],
        n,
    ):
        raise TwigError(
            "Partition cache does not match graph, memberships, MCL or inventory"
        )
    # A prior rejected setting has a diagnostic log but no usable partition.
    # Recheck the log instead of silently launching the same failed job.
    entries = data["grid"] + data.get("rejected", [])
    grid = {r["inflation"]: r for r in entries}
    if len(grid) != len(entries):
        raise TwigError("Duplicate cache setting")
    for row in data.get("rejected", []):
        row["log_sha256"] = data["hashes"][f"{row['inflation']}.log"]
    return grid


def _partition(args, graph, out, n, value, cached, base):
    """Reject numerical failures even when MCL returns zero and assigns every ID."""
    log = out / f"{value}.log"
    start = monotonic()
    if cached:
        previous = args.reuse / log.name
        if "log_sha256" in cached:
            _checked(previous, cached["log_sha256"])
        shutil.copyfile(previous, log)
    elif base is not None:
        shutil.copyfile(args.families / "mcl.log", log)
    else:
        result = graph.with_name("clusters.mci")
        with log.open("w") as f:
            status = subprocess.run(
                [
                    args.mcl,
                    str(graph),
                    "-I",
                    str(value),
                    "-o",
                    str(result),
                    "-te",
                    str(args.threads),
                    "-V",
                    "all",
                ],
                stdout=f,
                stderr=subprocess.STDOUT,
            )
        if status.returncode:
            raise TwigError(
                f"MCL exited with {status.returncode} at inflation {value}: "
                + log.read_text(errors="replace")[-500:]
            )
    with log.open(errors="replace") as f:
        problem = next(
            (
                line.strip()
                for line in f
                if any(
                    w in line.lower()
                    for w in (
                        "nonpositive sum",
                        "garbage entries",
                        "non-finite",
                        "not converged",
                    )
                )
            ),
            None,
        )
    if problem:
        if base is not None:
            raise TwigError(f"Baseline MCL numerical failure: {problem}")
        logger.warning(
            "Ignoring inflation {} due to MCL numerical failure: {}", value, problem
        )
        return {"inflation": value, "rejected": problem}
    if cached and "rejected" in cached:
        raise TwigError("Cached rejection does not match the MCL log")
    path = out / f"{value}.npy"
    if cached:
        previous = _checked(args.reuse / path.name, cached["sha256"])
        labels = np.load(previous, allow_pickle=False)
        # Idempotence alone misses a relabeled cluster whose representative
        # isn't the lowest index. Split and merger checks require canonical IDs.
        if (
            labels.dtype.kind != "i"
            or labels.shape != (n,)
            or labels.min() < 0
            or np.any(labels > np.arange(n))
            or not np.array_equal(labels[labels], labels)
        ):
            raise TwigError(f"Invalid cached membership for inflation {value}")
        if base is not None and not np.array_equal(labels, base):
            raise TwigError("Cached baseline differs from original family assignments")
    elif base is not None:
        labels = base
    else:
        labels = np.empty(n, dtype=np.int32)
        for group in _read_mcl(result, n):
            labels[group] = group[0]
        result.unlink()
    np.save(path, labels, allow_pickle=False)
    counts = np.bincount(labels)
    return dict(
        inflation=value,
        source="cache" if cached else "baseline" if base is not None else "mcl",
        seconds=round(monotonic() - start, 3),
        families=int((counts > 1).sum()),
        singletons=int((counts == 1).sum()),
        largest=int(counts.max()),
        sha256=digest_file(path),
        log_sha256=digest_file(log),
    )


def _alleles(args, out, source, searched, ids, base):
    """Call allelic pairs of phased samples when graft indexed native loci."""
    from twig.seqlab.allele_pairs import _phased, call_allele_pairs, write_allele_pairs

    if not args.prepared or not _phased(source):
        return None
    meta = upgrade_receipt(json.loads((args.prepared / "prepare.json").read_text()))
    # The neighborhood check in _evidence either verified the prepared index
    # or rebuilt one in this report.
    folder = (
        args.prepared / "neighborhoods"
        if "neighborhoods" in meta
        else out / "neighborhoods"
    )
    if not (folder / "loci.tsv.gz").is_file():
        logger.warning(
            "No native neighborhood index. Allelic pair retention is unassessed."
        )
        return None
    pairs = call_allele_pairs(args.search, source, *searched, folder)
    index = {p: i for i, (_, p) in enumerate(ids)}
    write_allele_pairs(out / "allele-pairs.tsv.gz", pairs, base, index)
    if not pairs:
        logger.warning("No allelic pairs found. Allelic pair retention is unassessed.")
        return None
    together = sum(base[index[a]] == base[index[b]] for _, a, b, _, _ in pairs)
    logger.info(
        "Found {:,} allelic pairs in {} phased samples; {:.1%} split at baseline",
        len(pairs),
        len({p[0] for p in pairs}),
        1 - together / len(pairs),
    )
    return dict(
        pairs=np.array(
            [(index[a], index[b]) for _, a, b, _, _ in pairs], dtype=np.int64
        ),
        samples=[p[0] for p in pairs],
    )


def _refine(args, out, tmp):
    from twig.seqlab.calibration_evidence import _clades, _evidence
    from twig.seqlab.calibration_score import _score

    start = monotonic()
    started = _now()
    receipt = args.families / "twig-families.json"
    pin = digest_file(receipt)
    rec = json.loads(receipt.read_text())
    if rec["format"] != "twig-families-v1" or rec["scoring"] not in (
        "pair-fit",
        "geometric-rbh",
    ):
        raise TwigError("Expected a twig families directory")
    original = float(rec["inflation"])
    grid = sorted(set([original, *args.inflation]))
    if len(grid) < 2 or not all(math.isfinite(v) and v > 1 for v in grid):
        raise TwigError(
            "Provide a distinct alternative inflation. All values must be finite and greater than 1."
        )
    if (
        args.threads < 1
        or args.large < 2
        or args.min_samples < 2
        or not 0 < args.min_retained <= 1
    ):
        raise TwigError(
            "Require positive threads, --large and --min-samples >= 2 and 0 < --min-retained <= 1"
        )
    logger.info("Checking baseline memberships, inventory and search receipt")
    members = _checked(args.families / "memberships.tsv", rec["memberships_sha256"])
    _checked(args.families / "unassigned.tsv", rec["unassigned_sha256"])
    search_pin = _checked(args.search / "search.json", rec["search_sha256"])
    source, ids, lengths = _load_search(args.search)
    # Allelic pairs are called between haplotypes, before they are pooled.
    searched = (ids, lengths)
    ids, lengths, hits = _pool(source, ids, lengths)
    n = len(ids)
    if (
        source["inventory_sha256"] != rec["inventory_sha256"]
        or rec["assigned"] + rec["unassigned"] != n
    ):
        raise TwigError("Baseline inventory mismatch")
    base, groups = _baseline(members, ids)
    mapping = _assembly_map(source.get("assembly_identities", {}))
    samples = [mapping.get(s, s) for s, _ in ids]
    if args.min_samples > len(set(samples)):
        raise TwigError("--min-samples exceeds the number of samples")
    clades = _clades(args, set(samples), len(lengths) != len(source["assemblies"]))
    cache = _cache(args.reuse, rec, n)
    fresh = [v for v in grid if v != original and v not in cache]
    if fresh:
        version = subprocess.check_output(
            [args.mcl, "--version"], text=True
        ).splitlines()[0]
        if version != rec["mcl"]:
            raise TwigError("Use the same MCL version as the baseline")
        graph = _write_graph(
            args.search, hits, lengths, rec["scoring"], args.threads, tmp
        )
        _checked(graph, rec["graph_sha256"])
    else:
        graph = None
        for r in source["hits"]:
            _checked(args.search / r["path"], r["sha256"])
    logger.info(
        "Verified {:,} proteins. Comparing {} settings on graph {}",
        n,
        len(grid),
        rec["graph_sha256"][:12],
    )
    valid = []
    rejected = []
    for value in grid:
        logger.info(
            "Inflation {} ({})",
            value,
            "cached" if value in cache else "baseline" if value == original else "MCL",
        )
        row = _partition(
            args,
            graph,
            out,
            n,
            value,
            cache.get(value),
            base if value == original else None,
        )
        (rejected if "rejected" in row else valid).append(row)
    if len(valid) < 2:
        raise TwigError(f"No valid alternative to baseline. Rejected {rejected}")
    pins, pairs, cases, contrasts = _evidence(
        args, out, members, pin, source, ids, lengths, samples, groups, base, clades
    )
    alleles = _alleles(args, out, source, searched, ids, base)
    if alleles is not None:
        pins["allele_pairs"] = digest_file(out / "allele-pairs.tsv.gz")
    if getattr(args, "reference_map", None):
        from twig.seqlab.locus_evidence import _compare_partitions

        pins["reference_map"] = _compare_partitions(args, out, valid, ids, groups)
    picks = _score(
        args,
        out,
        original,
        valid,
        base,
        groups,
        ids,
        samples,
        pairs,
        cases,
        contrasts=contrasts,
        alleles=alleles,
    )
    _checked(receipt, pin)
    _checked(members, rec["memberships_sha256"])
    _checked(search_pin, rec["search_sha256"])
    _json(
        out / "results.json",
        dict(
            format="twig-families-refine-v1",
            graph=rec["graph_sha256"],
            members=rec["memberships_sha256"],
            version=rec["mcl"],
            n=n,
            baseline=original,
            grid=valid,
            rejected=rejected,
            selected=picks,
            inputs=pins,
            min_samples=args.min_samples,
            large=args.large,
            min_retained=args.min_retained,
            command=getattr(args, "_command", None),
            started_at=started,
            elapsed_seconds=round(monotonic() - start, 2),
            hashes={p.name: digest_file(p) for p in out.iterdir() if p.is_file()},
        ),
    )


def run_families_refine(args):
    """Compare complete MCL partitions and publish an advisory report.

    Parameters
    ----------
    args : argparse.Namespace
        Search, baseline families, grid, evidence and output options.

    Returns
    -------
    None
        Prints the path to the recommendations table.

    Raises
    ------
    TwigError
        For stale inputs, invalid settings or incomplete partitions.
    """
    set_log_level("INFO")
    path = args.output.absolute()
    if args.families is None:
        if args.prepared or not (args.search / "prepare.json").is_file():
            raise TwigError(
                "Use -i prepared/ or -i search/ -f families/ [-p prepared/]"
            )
        args.prepared = args.search
        meta = upgrade_receipt(json.loads((args.prepared / "prepare.json").read_text()))
        paths = meta.get("family_inputs", {})
        if not paths.get("search") or not paths.get("families"):
            raise TwigError(
                "Missing source paths. Use -i search/ -f families/ -p prepared/"
            )
        args.search = Path(paths["search"])
        args.families = Path(paths["families"])
    lock = args.search / ".lock"
    from twig.seqlab.locus_evidence import _discover

    args.reference_map = _discover(args.prepared, getattr(args, "reference_map", None))
    if getattr(args, "reference_map", None) and not args.prepared:
        raise TwigError("Supply a matching prepared project with --reference-map")
    try:
        if path.exists() or path.is_symlink():
            raise TwigError(f"Choose a new output directory. {path} already exists.")
        path.parent.mkdir(parents=True, exist_ok=True)
        with lock.open("rb") if lock.exists() else nullcontext() as handle:
            if handle:
                fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
            with TemporaryDirectory(dir=path.parent, prefix=".calibrate-") as directory:
                tmp = Path(directory)
                out = tmp / "report"
                out.mkdir()
                _refine(args, out, tmp)
                out.rename(path)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        raise TwigError(f"Family refinement failed: {exc}") from exc
    logger.info("Advisory reports in {}. Original families unchanged.", path)
    print(path / "recommendations.tsv")
