"""Infer full-family DNA or protein trees from published alignment handoffs."""

import csv
import hashlib
import json
import os
import shutil
import subprocess
from argparse import Namespace
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic

import toytree

from twig.cli.receipt import _Invocation
from twig.seqlab.align_cds import _profile_records
from twig.seqlab.align_review import _index, _rows
from twig.seqlab.alignment_exclusions import (
    _coverage,
    _edited_alignment,
    _excluded_copies,
    _read_exclusions,
)
from twig.seqlab.orthogroup_cds import GROUP_LABEL
from twig.seqlab.partition_cds import _partition_text
from twig.seqlab.profile_agreement import _protein_backbone
from twig.utils import TwigError
from twig.utils.activity import _working
from twig.utils.provenance_schema import _atomic_json, digest_file


def _plan(review, *, aligned=False):
    tables = [
        review / f
        for f in ("gene-trees/input-manifest.tsv", "families.tsv", "copies.tsv")
    ]
    for path in tables:
        if not path.is_file():
            raise TwigError(
                f"Missing {path}. Supply a completed twig align project or a published review handoff."
            )
    pins = {str(p): digest_file(p) for p in tables}
    manifest = _index(
        _rows(tables[0], "orthogroup alignment_from_project_root sha256 decision"),
        "orthogroup",
    )
    family_fields = "status coverage" if aligned else "decision reason"
    families = _index(
        _rows(tables[1], f"orthogroup selected_alignment sha256 {family_fields}"),
        "orthogroup",
    )
    if aligned:
        # Use the published coverage decision, including families held by align.
        for g, row in families.items():
            eligible = row["coverage"] == "eligible" and row["status"] == "completed"
            if eligible and (
                g not in manifest
                or manifest[g]["decision"]
                not in {"default_passed_coverage", "profile_passed_coverage"}
            ):
                raise TwigError(f"{g}: missing or invalid alignment publication")
            row["decision"] = manifest[g]["decision"] if eligible else "hold"
            row["reason"] = f'{row["status"]}/{row["coverage"]}'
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
            (not aligned and r["decision"] not in {"baseline", "alternative"})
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
        (
            "orthogroup protein_id assembly baseline_status"
            if aligned
            else "orthogroup protein_id decision tree_included alignment_sha256 selection_eligibility"
        ),
    ):
        g, n = row["orthogroup"], row["protein_id"]
        if aligned and g in families:
            if row["baseline_status"] not in {
                "retained",
                "excluded",
                "family_rejected",
                "unassessed",
            } or (
                g in manifest and row["baseline_status"] not in {"retained", "excluded"}
            ):
                raise TwigError(f"{g}/{n}: invalid post-alignment copy status")
            row.update(
                decision=families[g]["decision"],
                tree_included=str(
                    g in manifest and row["baseline_status"] == "retained"
                ),
                alignment_sha256=families[g]["sha256"],
                selection_eligibility="unassessed",
            )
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


_ALIGNED_COPY_FIELDS = [
    "orthogroup",
    "protein_id",
    "assembly",
    "pretrim_status",
    "baseline_status",
    "decision",
    "tree_included",
    "alignment_sha256",
    "selection_eligibility",
]


def _completed_plan(root, signature, exclusions):
    """Read atomically published final receipts without waiting for summary tables."""
    families, copies, receipts = {}, {}, {}
    groups = signature["groups"]
    unknown = exclusions.keys() - set(groups)
    if unknown:
        raise TwigError(f"Exclusions name unplanned loci: {', '.join(sorted(unknown))}")
    if len(set(groups)) != len(groups) or any(
        not GROUP_LABEL.fullmatch(g) for g in groups
    ):
        raise TwigError(f"Invalid or duplicate planned loci in {root / 'run.json'}")
    for g in sorted(groups):
        path = root / "twig-post" / g / "family.json"
        try:
            raw = path.read_bytes()
        except FileNotFoundError:
            continue
        try:
            doc = json.loads(raw)
            group, status, coverage, count, retained, rel, sha = doc["family"]
            eligible = status == "completed" and coverage == "eligible"
            if group != g or eligible != bool(rel and sha) or bool(rel) != bool(sha):
                raise ValueError("inconsistent family state")
            source = Path(rel)
            if eligible and (
                source.is_absolute()
                or not (root / source).resolve().is_relative_to(root)
                or doc["files"].get(rel) != sha
            ):
                raise ValueError("alignment is not bound to its receipt")
            rows = {}
            for og, pid, assembly, pre, post in doc["copies"]:
                if og != g or not pid or not assembly or pid in rows:
                    raise ValueError("invalid copy ledger")
                if eligible and post not in {"retained", "excluded"}:
                    raise ValueError("invalid copy status")
                rows[pid] = dict(
                    zip(
                        _ALIGNED_COPY_FIELDS[:5],
                        (g, pid, assembly, pre, post),
                        strict=True,
                    )
                )
            if len(rows) != count:
                raise ValueError("copy count differs from receipt")
            members = {
                pid for pid, row in rows.items() if row["baseline_status"] == "retained"
            }
            if eligible and len(members) != retained:
                raise ValueError("retained copy count differs from receipt")
        except (TypeError, ValueError, KeyError) as exc:
            raise TwigError(f"{path}: {exc}") from exc
        entries = exclusions.get(g, {})
        held = entries.get(("inference", "family"))
        members -= _excluded_copies(entries, rows)
        decision, reason = "default_passed_coverage", f"{status}/{coverage}"
        if held:
            decision, reason = "hold", held["reason"]
        elif not eligible:
            decision = "hold"
        elif any(
            scope == "codons" and row["alignment_sha256"] != sha
            for (scope, _), row in entries.items()
        ):
            decision, reason = "hold", "codon exclusions belong to an earlier alignment"
        elif len(members) < 4:
            decision, reason = "hold", "fewer than four retained tips"
        elif (
            entries
            and _coverage(
                signature["coverage"], {rows[p]["assembly"] for p in members}
            )["failed"]
        ):
            decision, reason = "hold", "below study coverage after review exclusions"
        family = dict(
            decision=decision, reason=reason, selected_alignment=rel, sha256=sha
        )
        if decision != "hold" and (
            len(members) != retained or any(scope == "codons" for scope, _ in entries)
        ):
            edited, edited_sha = _edited_alignment(
                root / rel,
                sha,
                members,
                entries,
                expected_ids={
                    p for p, row in rows.items() if row["baseline_status"] == "retained"
                },
            )
            if edited:
                family.update(
                    edited_alignment=edited,
                    source_sha256=sha,
                    sha256=edited_sha,
                    reason="review exclusions",
                )
            else:
                family.update(decision="hold", reason="all codons excluded")
        if family["decision"] == "hold":
            family.update(selected_alignment="", sha256="")
        for pid, row in rows.items():
            row.update(
                decision=family["decision"],
                tree_included=str(family["decision"] != "hold" and pid in members),
                alignment_sha256=family["sha256"],
                selection_eligibility="unassessed",
            )
        families[g], copies[g] = family, rows
        receipts[g] = hashlib.sha256(raw).hexdigest()
    return families, copies, receipts


def _input_roots(inputs):
    # Python callers may still pass a single Path. The CLI accepts several paths
    # at once or repeated -i flags, with twig-post/ as an alias for its project.
    if isinstance(inputs, Path):
        inputs = [inputs]
    roots = []
    for path in inputs:
        root = path.resolve()
        if (
            root.is_dir()
            and root.name == "twig-post"
            and not (root / "families.tsv").exists()
        ):
            root = root.parent
        roots.append(root)
    if not roots:
        raise TwigError("Supply at least one alignment input directory")
    if len(set(roots)) != len(roots):
        raise TwigError("Choose distinct alignment input directories")
    return roots


def _alignment_signature(root):
    receipt = root / "run.json"
    if receipt.is_file():
        signature = json.loads(receipt.read_bytes()).get("signature")
        if isinstance(signature, dict) and {"groups", "coverage"} <= signature.keys():
            return signature
    return None


def _combine_completed(signatures):
    """Collect disjoint final receipts and remember each alignment's owning project."""
    planned = {}
    protected = set()
    families, copies, snapshots = {}, {}, {}
    provenance = []
    for number, (root, signature) in enumerate(signatures.items(), 1):
        raw, exclusions = _read_exclusions(root)
        batch_families, batch_copies, receipts = _completed_plan(
            root, signature, exclusions
        )
        # Overlay only linked retries of unsuccessful receipts. A retry must
        # never silently override an earlier alignment or a review exclusion.
        retry = signature.get("retry_from", {})
        parent = Path(retry["path"]) if retry else None
        overlaps = planned.keys() & set(signature["groups"])
        if overlaps:
            first = min(overlaps)
            if (
                parent not in signatures
                or any(planned[g] != parent for g in overlaps)
                or digest_file(parent / "run.json") != retry.get("run_sha256")
                or signature["coverage"] != signatures[parent]["coverage"]
                or signature.get("selection_sha256")
                != signatures[parent].get("selection_sha256")
            ):
                raise TwigError(
                    f"{first}: overlapping alignment inputs {planned[first]} and {root}"
                )
            for g in overlaps:
                if g in protected or (
                    g in families
                    and families[g]["reason"]
                    not in {
                        "failed/unassessed",
                        "timeout/unassessed",
                        "deferred/unassessed",
                    }
                ):
                    raise TwigError(f"{g}: duplicate completed or reviewed family")
        for g in signature["groups"]:
            if g in batch_families or g not in planned:
                planned[g] = root
        protected.update(exclusions)
        families.update(batch_families)
        copies.update(batch_copies)
        path = (
            f"input-exclusions/{number:03d}.tsv"
            if len(signatures) > 1
            else "input-exclusions.tsv"
        )
        snapshots[path] = raw
        provenance.append(
            dict(
                path=str(root),
                alignment_receipts=receipts,
                alignment_signature_sha256=hashlib.sha256(
                    json.dumps(signature, sort_keys=True).encode()
                ).hexdigest(),
                exclusions_sha256=hashlib.sha256(raw).hexdigest(),
                exclusions_snapshot=path,
            )
        )

    if not families:
        roots = ", ".join(str(root) for root in signatures)
        raise TwigError(f"No completed alignment receipts available in {roots}")
    if len(signatures) == 1:
        metadata = dict(provenance[0])
        metadata["aligned"] = metadata.pop("path")
    else:
        metadata = dict(
            aligned=[str(root) for root in signatures], alignment_inputs=provenance
        )
    return families, copies, planned, snapshots, metadata


def _infer(g, family, copies, review, out, binary, args):
    work = out / "families" / g
    work.mkdir(parents=True)
    source = review / family["selected_alignment"]
    sha = family["sha256"]
    # Parse the verified snapshot itself so a later source edit cannot affect the job.
    snapshot = work / "reviewed.nt.fa"
    if "edited_alignment" in family:
        if digest_file(source) != family["source_sha256"]:
            raise TwigError(f"{g}: baseline alignment checksum mismatch")
        snapshot.write_bytes(family["edited_alignment"])
    else:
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
    peptide = args.sequence_type == "pep"
    model = args.model or ("LG+G4" if peptide else "GTR+G4")
    with (work / "input.fa").open("x") as stream:
        for alias, n in names.items():
            # IQ-TREE requires a DNA alphabet. Record MACSE frameshift markers as
            # unknown observations at those positions while preserving all columns.
            sequence = (
                _protein_backbone(seqs[n]) if peptide else seqs[n].replace("!", "N")
            )
            stream.write(f">{alias}\n{sequence}\n")
    cmd = [
        binary,
        "-s",
        "input.fa",
        "-st",
        "AA" if peptide else "DNA",
        "-m",
        model,
        *(
            [
                "-B",
                str(args.bootstrap),
                "--bnni",
                "--alrt",
                str(args.bootstrap),
                "--boot-trees",
            ]
            if args.bootstrap
            else []
        ),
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
                len(next(iter(seqs.values()))),
                2 if scheme == "12+3" else 3,
                ["DNA" if model == "MFP" else model],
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
        sequence_type=args.sequence_type,
        model=model,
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
            pass_fds=getattr(args, "worker_fds", ()),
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
    elapsed = round(monotonic() - start, 3)
    if "block_test" in family:
        from twig.treelab.block_sensitivity import _compare_blocks

        _compare_blocks(
            _infer,
            g,
            family,
            copies,
            review,
            work,
            binary,
            args,
            target,
            set(final.get_tip_labels()),
        )
    return dict(
        tree=str(target.relative_to(out)),
        tree_sha256=digest_file(target),
        tips=final.ntips,
        seconds=elapsed,
    ), set(final.get_tip_labels())


def run_tree_infer(args: Namespace) -> Path:
    """Infer and verify full-family trees, preserving reviewed copy assessments.

    Inference runs and Slurm workers send temporary files to one node-local
    scratch directory chosen by ``--tmpdir`` or ``TWIG_TMPDIR`` (see
    :mod:`twig.utils.scratch`).

    Args
    ----
    args : Namespace
        Disjoint alignment projects or one reviewed handoff, sequence type, model and codon
        partitions, IQ-TREE executable, workers, threads, seed and output directory.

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
    if getattr(args, "slurm_init", None) is not None or getattr(
        args, "finalize", False
    ):
        return _run_tree_infer(args)
    from twig.utils.scratch import process_scratch

    with process_scratch(getattr(args, "tmpdir", None), command="tree-infer"):
        return _run_tree_infer(args)


def _run_tree_infer(args: Namespace) -> Path:
    """Infer and verify full-family trees, preserving reviewed copy assessments.

    Args
    ----
    args : Namespace
        Disjoint alignment projects or one reviewed handoff, sequence type, model and codon
        partitions, IQ-TREE executable, workers, threads, seed and output directory.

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
    if getattr(args, "extend", None) and getattr(args, "slurm_init", None) is None:
        raise TwigError(
            "--extend PRIOR_DIR requires --slurm-init and a new output directory"
        )
    if getattr(args, "batch", None) is not None or getattr(args, "finalize", False):
        if getattr(args, "block_sensitivity", False):
            raise TwigError("Specify --block-sensitivity at Slurm initialization")
        from twig.treelab.tree_slurm import _tree_batch

        if args.input:
            raise TwigError(
                "Use -o without -i to run or finalize an initialized Slurm tree project"
            )
        return _tree_batch(args)
    if not args.input:
        raise TwigError("Supply one or more alignment inputs with -i")
    invocation = _Invocation(args)
    if args.bootstrap != 0 and args.bootstrap < 1000:
        raise TwigError(
            "--bootstrap must be 0 or at least 1000 for IQ-TREE ultrafast bootstrap"
        )
    if min(args.threads, args.workers, args.seed) < 1:
        raise TwigError("Threads, workers and seed must be positive")
    if args.sequence_type == "pep" and args.codon_partitions != "none":
        raise TwigError("Codon partitions require --sequence-type cds")
    roots = _input_roots(args.input)
    signatures = {root: _alignment_signature(root) for root in roots}
    snapshots = {}
    if all(signature is not None for signature in signatures.values()):
        families, copies, origins, snapshots, metadata = _combine_completed(signatures)
        pins, header = {}, _ALIGNED_COPY_FIELDS
    else:
        if len(roots) != 1:
            raise TwigError(
                "Multiple inputs require alignment projects with run.json signatures"
            )
        (review,) = roots
        ledger = review / "families.tsv"
        if not ledger.is_file():
            raise TwigError(
                f"Missing {ledger}. Supply an alignment project or published review handoff."
            )
        with ledger.open(newline="") as stream:
            columns = set(next(csv.reader(stream, delimiter="\t"), []))
        aligned = {"coverage", "status"} <= columns
        if aligned == ({"decision", "reason"} <= columns):
            raise TwigError(
                f"{ledger}: cannot distinguish alignment and review ledgers"
            )
        families, copies, pins = _plan(review, aligned=aligned)
        with (review / "copies.tsv").open(newline="") as stream:
            header = next(csv.reader(stream, delimiter="\t"))
        if aligned:
            header += [
                "decision",
                "tree_included",
                "alignment_sha256",
                "selection_eligibility",
            ]
        origins = dict.fromkeys(families, review)
        metadata = {"aligned" if aligned else "reviewed": str(review)}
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
    meta = dict(
        **metadata,
        sequence_type=args.sequence_type,
        model=args.model or ("LG+G4" if args.sequence_type == "pep" else "GTR+G4"),
        sources=pins,
        bootstrap=args.bootstrap,
        iqtree=binary,
        version=version,
        iqtree_sha256=digest_file(Path(binary)) if groups else None,
        toytree=toytree.__version__,
        threads=args.threads,
        workers=args.workers,
        seed=args.seed,
        codon_partitions=args.codon_partitions,
    )
    if getattr(args, "block_sensitivity", False):
        from twig.treelab.block_sensitivity import _bind_preview

        if not all(signatures.values()) or not any(
            s.get("review_alignment_blocks") or s.get("homology_preview")
            for s in signatures.values()
        ):
            raise TwigError(
                "--block-sensitivity requires a twig align project using --review-alignment-blocks or --homology-preview"
            )
        entries = metadata.get("alignment_inputs", [metadata])
        hashes = {
            Path(entry.get("path", entry.get("aligned"))): entry["alignment_receipts"]
            for entry in entries
        }
        for g in groups:
            source = origins[g]
            families[g]["block_test"] = _bind_preview(
                source, g, families[g], hashes[source][g]
            )
        meta["block_sensitivity"] = True
    if getattr(args, "slurm_init", None) is not None:
        from twig.treelab.tree_slurm import _initialize_trees

        return _initialize_trees(
            args,
            invocation,
            out,
            meta,
            families,
            copies,
            origins,
            snapshots,
            header,
            signatures,
        )
    out.mkdir(parents=True)
    with invocation.record(out / "run.json", details=meta) as receipt:
        fields = [
            "orthogroup",
            "decision",
            "reason",
            "status",
            "alignment_sha256",
            "tree",
            "tree_sha256",
            "tips",
            "seconds",
            "error",
        ]
        copy_fields = ["in_inferred_tree", "tree", "tree_sha256", "inference_status"]
        for relative, raw in snapshots.items():
            destination = out / relative
            destination.parent.mkdir(exist_ok=True)
            destination.write_bytes(raw)
        if set(copy_fields) & set(header):
            raise TwigError("Copy table already has inference columns")

        def job(g):
            try:
                with _working(out, g, families[g]["sha256"]):
                    data, tips = _infer(
                        g, families[g], copies[g], origins[g], out, binary, args
                    )
                    result = dict(status="completed", **data)
                    # Workers finish out of order. Expose only verified, finished fits
                    # immediately while retaining deterministic ordering in trees.tsv.
                    _atomic_json(
                        out / "families" / g / "inference.json",
                        dict(
                            orthogroup=g,
                            alignment_sha256=families[g]["sha256"],
                            **result,
                        ),
                    )
                    return result, tips
            except Exception as exc:
                return dict(status="failed", error=str(exc)), set()

        errors = receipt["errors"] = []
        with (
            ThreadPoolExecutor(max_workers=args.workers) as pool,
            (out / "trees.tsv").open("x", newline="") as ft,
            (out / "copies.tsv").open("x", newline="") as fc,
        ):
            tw = csv.DictWriter(
                ft, fieldnames=fields, delimiter="\t", lineterminator="\n"
            )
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
        if meta.get("block_sensitivity"):
            from twig.treelab.block_sensitivity import _publish_blocks

            _publish_blocks(out, families)
        if any(digest_file(Path(p)) != sha for p, sha in pins.items()):
            errors.append("Reviewed source tables changed during inference")
        if errors:
            raise TwigError(
                f"{len(errors)} inference errors; see {out / 'trees.tsv'} and {out / 'run.json'}"
            )
    return out
