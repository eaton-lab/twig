"""Infer full-family nucleotide trees from the exact approved alignment handoff."""

import csv
import os
import shutil
import subprocess
from argparse import Namespace
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic

import toytree

from twig.seqlab.align_cds import _profile_records
from twig.seqlab.align_review import _index, _rows
from twig.seqlab.partition_cds import _partition_text
from twig.utils import TwigError
from twig.utils.activity import _working
from twig.utils.provenance_schema import _atomic_json, digest_file


def _plan(review):
    tables = [
        review / f
        for f in ("gene-trees/input-manifest.tsv", "families.tsv", "copies.tsv")
    ]
    pins = {str(p): digest_file(p) for p in tables}
    manifest = _index(
        _rows(tables[0], "orthogroup alignment_from_project_root sha256 decision"),
        "orthogroup",
    )
    families = _index(
        _rows(tables[1], "orthogroup decision reason selected_alignment sha256"),
        "orthogroup",
    )
    if manifest.keys() != {g for g, r in families.items() if r["decision"] != "hold"}:
        raise TwigError(
            "Review decisions and tree manifest disagree about selected families"
        )
    for g, r in families.items():
        if r["decision"] == "hold":
            if r["sha256"] or r["selected_alignment"]:
                raise TwigError(f"{g}: held family has an alignment")
            continue
        m = manifest[g]
        if (
            r["decision"] not in {"baseline", "alternative"}
            or m["decision"] != r["decision"]
            or not r["sha256"]
            or m["sha256"] != r["sha256"]
            or m["alignment_from_project_root"] != r["selected_alignment"]
            or not (review / r["selected_alignment"]).resolve().is_relative_to(review)
        ):
            raise TwigError(f"{g}: invalid reviewed alignment binding")
    copies = defaultdict(dict)
    for row in _rows(
        tables[2],
        "orthogroup protein_id decision tree_included alignment_sha256 selection_eligibility",
    ):
        g, n = row["orthogroup"], row["protein_id"]
        if (
            g not in families
            or not n
            or n in copies[g]
            or row["decision"] != families[g]["decision"]
            or row["alignment_sha256"] != families[g]["sha256"]
            or row["tree_included"] not in {"True", "False"}
            or (g not in manifest and row["tree_included"] == "True")
        ):
            raise TwigError(f"{g}/{n}: inconsistent or duplicate reviewed copy")
        copies[g][n] = row
    return families, copies, pins


def _infer(g, family, copies, review, out, binary, args):
    work = out / "families" / g
    work.mkdir(parents=True)
    source = review / family["selected_alignment"]
    sha = family["sha256"]
    # Parse the verified snapshot itself so a later source edit cannot affect the job.
    snapshot = work / "reviewed.nt.fa"
    shutil.copyfile(source, snapshot)
    if digest_file(snapshot) != sha:
        raise TwigError(f"{g}: alignment checksum mismatch")
    seqs = _profile_records(snapshot, aligned=True)
    if set(seqs) != {n for n, r in copies.items() if r["tree_included"] == "True"}:
        raise TwigError(f"{g}: FASTA tips differ from reviewed copy membership")
    if len(seqs) < 4:
        raise TwigError(
            f"{g}: supported unrooted tree inference requires at least four tips"
        )
    names = {f"T{i:06d}": n for i, n in enumerate(seqs, 1)}
    _atomic_json(work / "tip-map.json", names)
    with (work / "input.fa").open("x") as stream:
        for alias, n in names.items():
            # IQ-TREE requires a DNA alphabet. Record MACSE frameshift markers as
            # unknown observations at those positions while preserving all columns.
            stream.write(f">{alias}\n{seqs[n].replace('!', 'N')}\n")
    cmd = [
        binary,
        "-s",
        "input.fa",
        "-st",
        "DNA",
        "-m",
        "GTR+G4",
        "-B",
        "1000",
        "--bnni",
        "--alrt",
        "1000",
        "--boot-trees",
        "-keep-ident",
        "-nt",
        str(args.threads),
        "-seed",
        str(args.seed),
        "--prefix",
        "ml",
    ]
    scheme = args.codon_partitions
    partition_sha = None
    if scheme != "none":
        partitions = work / "codon.partitions"
        partitions.write_text(
            _partition_text(
                len(next(iter(seqs.values()))), 2 if scheme == "12+3" else 3, ["GTR+G4"]
            )
        )
        partition_sha = digest_file(partitions)
        cmd.extend(["-p", partitions.name])
    receipt = dict(
        codon_partitions=scheme,
        partition_sha256=partition_sha,
        alignment=str(source),
        alignment_sha256=sha,
        command=cmd,
        masked_frameshift_markers=sum(s.count("!") for s in seqs.values()),
        input_sha256=digest_file(work / "input.fa"),
        tip_map_sha256=digest_file(work / "tip-map.json"),
    )
    _atomic_json(work / "command.json", receipt)
    start = monotonic()
    with (work / "stdout.log").open("x") as log:
        proc = subprocess.run(
            cmd,
            cwd=work,
            stdout=log,
            stderr=subprocess.STDOUT,
            env={**os.environ, "OMP_NUM_THREADS": str(args.threads)},
        )
    if proc.returncode:
        raise TwigError(
            f"{g}: IQ-TREE exited {proc.returncode}; see {work/'stdout.log'}"
        )
    tree = toytree.tree(work / "ml.treefile", internal_labels="name")
    if tree.ntips != len(names) or set(tree.get_tip_labels()) != names.keys():
        raise TwigError(f"{g}: inferred tip IDs differ from IQ-TREE inputs")
    for node in tree:
        if node.is_leaf():
            node.name = names[node.name]
    target = work / "gene-tree.nwk"
    tree.write(target, internal_labels="name", internal_labels_formatter=None)
    final = toytree.tree(target, internal_labels="name")
    if final.ntips != len(seqs) or set(final.get_tip_labels()) != seqs.keys():
        raise TwigError(f"{g}: restored tree tips differ from reviewed IDs")
    return dict(
        tree=str(target.relative_to(out)),
        tree_sha256=digest_file(target),
        tips=final.ntips,
        seconds=round(monotonic() - start, 3),
    ), set(final.get_tip_labels())


def run_tree_infer(args: Namespace) -> Path:
    """Infer and verify full-family trees, preserving reviewed copy assessments.

    Args
    ----
    args : Namespace
        Reviewed alignment directory, IQ-TREE executable, workers, threads,
        seed and new output directory.

    Returns
    -------
    Path
        Output directory with tree and copy tables and per-family evidence.

    Raises
    ------
    TwigError
        If the review is inconsistent, inputs change, or inference fails.
    OSError
        If required files or outputs cannot be accessed.
    """
    if min(args.threads, args.workers, args.seed) < 1:
        raise TwigError("Threads, workers and seed must be positive")
    review = args.reviewed.resolve()
    families, copies, pins = _plan(review)
    groups = [g for g, r in families.items() if r["decision"] != "hold"]
    binary = shutil.which(args.iqtree)
    if groups and not binary:
        raise TwigError(f"IQ-TREE executable unavailable: {args.iqtree}")
    version = ""
    if groups:
        binary = str(Path(binary).resolve())
        version = subprocess.run(
            [binary, "--version"], capture_output=True, text=True, check=True
        ).stdout.strip()
    out = args.output.resolve()
    if out.exists():
        raise TwigError(f"Choose a new output directory: {out}")
    out.mkdir(parents=True)
    meta = dict(
        reviewed=str(review),
        sources=pins,
        iqtree=binary,
        version=version,
        iqtree_sha256=digest_file(Path(binary)) if groups else None,
        toytree=toytree.__version__,
        threads=args.threads,
        workers=args.workers,
        seed=args.seed,
        codon_partitions=args.codon_partitions,
    )
    _atomic_json(out / "run.json", dict(meta, status="running"))
    fields = "orthogroup decision reason status alignment_sha256 tree tree_sha256 tips seconds error".split()
    copy_fields = ["in_inferred_tree", "tree", "tree_sha256", "inference_status"]
    with (review / "copies.tsv").open(newline="") as f:
        header = next(csv.reader(f, delimiter="\t"))
    if set(copy_fields) & set(header):
        raise TwigError("Copy table already has inference columns")

    def job(g):
        try:
            with _working(out, g, families[g]["sha256"]):
                data, tips = _infer(
                    g, families[g], copies[g], review, out, binary, args
                )
                result = dict(status="completed", **data)
                # Workers finish out of order. Expose only verified, finished fits
                # immediately while retaining deterministic ordering in trees.tsv.
                _atomic_json(
                    out / "families" / g / "inference.json",
                    dict(
                        orthogroup=g, alignment_sha256=families[g]["sha256"], **result
                    ),
                )
                return result, tips
        except Exception as exc:
            return dict(status="failed", error=str(exc)), set()

    errors = []
    with ThreadPoolExecutor(max_workers=args.workers) as pool, (out / "trees.tsv").open(
        "x", newline=""
    ) as ft, (out / "copies.tsv").open("x", newline="") as fc:
        tw = csv.DictWriter(ft, fieldnames=fields, delimiter="\t", lineterminator="\n")
        cw = csv.DictWriter(
            fc, fieldnames=header + copy_fields, delimiter="\t", lineterminator="\n"
        )
        tw.writeheader()
        cw.writeheader()
        results = iter(pool.map(job, groups))
        for g, fam in families.items():
            result, tips = (
                next(results)
                if fam["decision"] != "hold"
                else (dict(status="held"), set())
            )
            tw.writerow(
                dict(
                    orthogroup=g,
                    decision=fam["decision"],
                    reason=fam["reason"],
                    alignment_sha256=fam["sha256"],
                    **result,
                )
            )
            # Let a live review attach this verified fit while later families run.
            ft.flush()
            for n, r in copies[g].items():
                cw.writerow(
                    dict(
                        **r,
                        in_inferred_tree=n in tips,
                        tree=result.get("tree", ""),
                        tree_sha256=result.get("tree_sha256", ""),
                        inference_status=result["status"],
                    )
                )
            if result["status"] == "failed":
                errors.append(f"{g}: {result['error']}")
    if any(digest_file(Path(p)) != sha for p, sha in pins.items()):
        errors.append("Reviewed source tables changed during inference")
    _atomic_json(
        out / "run.json",
        dict(meta, status="failed" if errors else "completed", errors=errors),
    )
    if errors:
        raise TwigError(
            f"{len(errors)} inference errors; see {out/'trees.tsv'} and {out/'run.json'}"
        )
    return out
