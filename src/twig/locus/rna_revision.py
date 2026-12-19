"""Test copy switches with independent RNA libraries and preserve the baseline."""

import json
import shutil
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from loguru import logger

from twig.cli.receipt import _Invocation
from twig.locus.locus_summary import _write_table
from twig.locus.rna_evidence import (
    _MAX_WEAK_MIXED,
    _align_panel,
    _case,
    _context_policy,
    _libraries,
    _scan,
)
from twig.locus.rna_mask import _mask_policy, _project, _select_mask
from twig.locus.transcript_review import _checked_baseline, _fasta, _rows, _save_fasta
from twig.seqlab.align import _family
from twig.seqlab.align_slurm import _checked_panel
from twig.seqlab.family_workflow import _locked_path
from twig.seqlab.orthogroup_cds import GROUP_LABEL
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.legacy import renamed, upgrade_receipt


def _mask_enabled(args):
    # An omitted flag is distinct from an explicit opt-out in RNA mode.
    return getattr(args, "rna_mask", None) is not False


def _check_options(args):
    other = (
        "reference_map",
        "placements_only",
        "rescue_assemblies",
        "targets",
        "one_per_locus",
        "miniprot",
        "macse",
        "trimal",
        "diamond",
        "minimap2",
        "tool_resource",
        "coverage_test",
        "mem_length_test",
        "cache_dir",
    )
    if (
        not args.aligned
        or any(getattr(args, k, None) for k in other)
        or args.threads != 1
        or args.cache_mode != "reuse"
        or args.max_genomic_candidates != 2
    ):
        raise TwigError(
            "Use --rna-libraries with -i and no genome search, model or cache overrides"
        )
    if args.timeout < 1 or (args.workers is not None and args.workers < 1):
        raise TwigError("RNA --workers and --timeout must be positive")


def _inputs(args):
    """Verify immutable align inputs before accessing any raw libraries."""
    base = args.aligned.resolve()
    if not all(
        (base / name).is_file() for name in ("run.json", "families.tsv", "copies.tsv")
    ):
        raise TwigError("RNA revision requires a finalized alignment project")
    signature = json.loads((base / "run.json").read_text())["signature"]
    evidence = signature.get("locus_evidence", {})
    if not evidence.get("switches_sha256"):
        raise TwigError(
            "No copy-switch screen. Supply a new alignment with copy evidence, e.g. --reference-map"
        )
    if signature.get("family_calibration"):
        raise TwigError("RNA revision cannot replay per-family calibration overrides")
    prepared = (args.reference_prepared or Path(signature["prepared"])).resolve()
    signature["prepared"] = str(prepared)
    meta = upgrade_receipt(
        json.loads(
            _locked_path(
                prepared / "prepare.json", evidence["prepared_sha256"]
            ).read_text()
        )
    )
    folder = base / "locus-inputs"
    audit = _locked_path(folder / "copy-switches.tsv", evidence["switches_sha256"])
    assignments = _locked_path(
        folder / "copy-assignments.tsv", evidence["assignments_sha256"]
    )
    groups = evidence["groups"]
    requested = set(args.groups or groups)
    valid = set(groups) | {r["parent"] for r in groups.values()}
    if requested - valid or any(not GROUP_LABEL.fullmatch(g) for g in valid):
        raise TwigError("Choose a parent or alignment group present in this project")
    chosen = {
        g for g, r in groups.items() if g in requested or r["parent"] in requested
    }
    flags = [r for r in _rows(audit) if r["orthogroup"] in chosen]
    libraries = _libraries(args.rna_libraries, meta["assemblies"])
    active = sorted({r["orthogroup"] for r in flags if r["assembly"] in libraries})
    if not active:
        return signature, flags, libraries, {}, {}, [], {}
    # Use the same input, program and code fingerprints as a distributed replay.
    panel, policy, post = _checked_panel(signature, active, base)
    published = {r["orthogroup"]: r for r in _rows(base / "families.tsv")}
    if any(g not in published or published[g]["status"] != "completed" for g in active):
        raise TwigError(
            "Only completed families can be revised. Select them with --groups"
        )
    records = _checked_baseline(base, panel)
    parents = {groups[g]["parent"] for g in active}
    labels = defaultdict(dict)
    for row in _rows(assignments):
        if row["parent"] in parents:
            label = row["candidate_copy"]
            if row["support"] == "review" or "copy_switch_" in row["flags"]:
                label = ""
            labels[row["parent"]][row["protein_id"]] = label
    for g, rec in records.items():
        entry = groups[g]
        info = json.loads((folder / g / "evidence.json").read_text())
        if (
            rec["inputs"].get("locus_sha256") != entry["sha256"]
            or rec["inputs"]["settings"] != signature["settings"]
            or published[g]["sha256"] != rec["family"][-1]
        ):
            raise TwigError(f"{g}: baseline does not match frozen evidence or settings")
        rec["evidence"] = info
        if _mask_enabled(args) and rec["family"][2] == "eligible":
            rec["source"] = _locked_path(
                base / published[g]["selected_alignment"], rec["family"][-1]
            )
        rec["retained"] = {row[1] for row in rec["copies"] if row[4] == "retained"}
    return signature, flags, libraries, panel, records, post, labels


def _alternatives(rec, pid):
    """Only reconsider actual losers from the same parent and protected copy."""
    rows = rec["evidence"]["records"]
    original = rows[pid]
    if not original["parent"] or original["parent_type"] not in (
        "assembler",
        "transcript_gff",
    ):
        return []
    return sorted(
        p
        for p, winner in rec["isoform_winners"].items()
        if winner == pid
        and not rows[p].get("copy_switch")
        and rows[p]["support"] != "review"
        and rows[p]["rank"] >= 2
        and all(
            rows[p][k] == original[k]
            for k in ("assembly", "copy", "parent_type", "parent", "protect")
        )
    )


def _cases(flags, libraries, records, signature, labels, timeout, *, mask=False):
    """Generate all target windows once per parent before a sample's single scan."""
    cases = defaultdict(dict)
    targets = defaultdict(list)
    for row in flags:
        g, p, assembly = row["orthogroup"], row["protein_id"], row["assembly"]
        row["assessment"] = "no_library"
        if assembly not in libraries:
            continue
        rec = records[g]
        if p not in rec["held"] | rec["retained"]:
            row["assessment"] = "already_excluded"
            continue
        targets[row["parent"]].append(row)
    for parent, rows in targets.items():
        root = Path(signature["prepared"])
        seqs = _fasta(root / "orthogroups" / parent / "input.cds.fa")
        if seqs.keys() != labels[parent].keys():
            raise TwigError(f"{parent}: missing competing copy assignments")
        logger.info(
            "Locating diagnostic sites in {} for {} candidate(s)", parent, len(rows)
        )
        panel = _align_panel(seqs, timeout)
        mapping = signature["coverage"].get("assembly_map") or {}
        samples = {p: mapping.get(p.split("__")[0], p.split("__")[0]) for p in seqs}
        for row in rows:
            g, p, assembly = row["orthogroup"], row["protein_id"], row["assembly"]
            rec = records[g]
            r = rec["evidence"]["records"][p]
            # Keep the tested copy's label, but withhold every flagged peer
            # from the diagnostic-site vote, including other isoforms.
            case = _case(
                panel,
                {**labels[parent], p: r["copy"]},
                samples,
                p,
                r["copy_switch"],
                _alternatives(rec, p),
                mask=mask,
            )
            if not case:
                row["assessment"] = "uninformative_markers"
                continue
            row.update(
                sites=[i + 1 for i in case["sites"]],
                equivalent_alternatives=case["equivalent_alternatives"],
                left_alleles=case["alleles"][0].decode(),
                right_alleles=case["alleles"][1].decode(),
            )
            cases[assembly][p] = case
    return cases


def _assess(row, observations, mask=None):
    """Require positive controls for both unmixed paths in the same library."""
    pid = row["protein_id"]
    counts = Counter()
    weak = Counter()
    for obs in observations:
        counts.update(obs["counts"])
        weak.update(obs.get("weak_links", {}))
    weak_mixed = weak["LR"] + weak["RL"]
    row.update(
        left_links=counts["LL"],
        right_links=counts["RR"],
        assembled_links=counts["LR"],
        reciprocal_links=counts["RL"],
        exact_spans=counts[pid],
        weak_links=dict(weak),
    )
    controls = [
        o
        for o in observations
        if min(o["starts"]["LL"], o["starts"]["RR"]) >= 3
        and o["counts"]["LL"] + o["counts"]["RR"] >= 20
    ]
    # Only a singleton with poor flanking alignment can lose its veto.
    # Repeated weak links, even across libraries, need manual adjudication.
    if counts["LR"] or counts["RL"] or counts[pid] or weak_mixed > _MAX_WEAK_MIXED:
        if any(o["starts"][pid] >= 3 for o in observations):
            row["assessment"] = "junction_supported_review"
        else:
            row["assessment"] = "conflicting_links_review"
    elif not controls:
        row["assessment"] = "insufficient_linkage"
    else:
        row["assessment"] = "likely_assembly_artifact"
        # Exact spans must be present in a library with both positive controls.
        # Distinct full CDSs can share a local window and remain ambiguous.
        alternatives = sorted(
            {
                p
                for obs in controls
                for p, n in obs["starts"].items()
                if p not in {"LL", "RR", "LR", "RL", pid} and n >= 3
            }
        )
        row["supported_alternatives"] = alternatives
        if len(alternatives) == 1:
            row["replacement"] = alternatives[0]
    if mask is not None:
        row["mask_status"] = (
            _select_mask(row, mask, controls)
            if row["assessment"] == "likely_assembly_artifact"
            else "not_artifact"
        )


def _trial(root, args, sig, group, inputs, rec, post, changes):
    """Reapply original family settings and only propose a successful filtered trial."""
    trial = root / "trials" / group
    body = rec["evidence"]
    excluded = set()
    rescues = set()
    masks = {}
    source = (
        _fasta(rec["source"])
        if any(r.get("_mask") for r in changes) and "source" in rec
        else {}
    )
    for row in changes:
        p = row["protein_id"]
        if row.get("_mask"):
            # Keep the ordinary exclusion if trimming destroyed an anchor.
            if p in source and _project(source[p], row["_mask"]):
                masks[p] = row
                continue
            row["mask_status"] = "unsafe_baseline_projection"
        excluded.add(p)
        body["records"][p]["copy_switch"]["action"] = "hold"
        if other := row.get("replacement"):
            body["records"][other]["rna_preferred"] = True
            rescues.add(other)
    path = trial / "locus-inputs" / group / "evidence.json"
    path.parent.mkdir(parents=True)
    _atomic_json(path, body)
    logger.info(
        "Testing {} with {} replacement(s) and {} mask(s)",
        group,
        len(rescues),
        len(masks),
    )
    # A mask alone changes no membership or columns. Start with the exact
    # published tree input so unrelated sequences cannot drift.
    if excluded:
        options = {
            k: sig[k]
            for k in (
                "adaptive_post",
                "selection_copy_mask",
                "selection_insertions",
                "check_recovered_blocks",
                "check_alignment_blocks",
                "review_alignment_blocks",
                "homology_preview",
            )
            if k in sig
        }
        family, copies = _family(
            (group, inputs),
            root=trial,
            policy=renamed(sig["coverage"]),
            post_options=post,
            settings=sig["settings"],
            timeout=args.timeout,
            core_warning=sig.get("shared_core_warning", False),
            locus=dict(sha256=digest_file(path), prepared=sig["prepared"]),
            **options,
        )
    else:
        family, copies = rec["family"], rec["copies"]
    if family[1] not in {"completed", "rejected"}:
        raise TwigError(f"{group}: RNA alignment {family[1]}. Inspect {trial}")
    after = {r[1] for r in copies if r[4] == "retained"}
    before = rec["retained"]
    if (
        family[2] != "eligible"
        or after & excluded
        or not rescues <= after
        or after != (before - excluded) | rescues
    ):
        for row in changes:
            row["trial"] = "review_coverage_or_membership"
        return None
    # Preserve both exact FASTA snapshots for the ordinary review apply gate.
    base = next(
        name
        for name in rec["files"]
        if Path(name).parts[-3:] == ("twig-post", group, "filtered.nt.fa")
    )
    shutil.copyfile(
        _locked_path(args.aligned / base, rec["files"][base]), trial / "baseline.nt.fa"
    )
    receipt = dict(
        status="rna_revision",
        baseline="baseline.nt.fa",
        baseline_sha256=rec["files"][base],
        alternative=family[-2],
        alternative_sha256=family[-1],
    )
    source = (
        _locked_path(trial / family[-2], family[-1])
        if excluded
        else _locked_path(rec["source"], family[-1])
    )
    if masks:
        # Other exclusions or replacements can move columns in a replay.
        # Reproject on that exact FASTA and publish only an all-or-none trial.
        seqs = _fasta(source)
        receipt["masks"] = {}
        for pid, row in masks.items():
            result = _project(seqs[pid], row["_mask"])
            if result is None:
                row["mask_status"] = "unsafe_trial_projection"
                for change in changes:
                    change["trial"] = "review_mask_projection"
                return None
            seqs[pid], row["mask_codons"] = result
            receipt["masks"][pid] = {
                key: row[key]
                for key in (
                    "mask_codons",
                    "mask_sites",
                    "mask_anchors",
                    "mask_support",
                    "mask_internal_differences",
                )
            }
        dest = trial / "masked.nt.fa"
        _save_fasta(dest, seqs)
        receipt.update(alternative=dest.name, alternative_sha256=digest_file(dest))
        for row in masks.values():
            row["mask_status"] = "masked"
    _atomic_json(trial / "rescue.json", receipt)
    rows = []
    for _, p, *_ in copies:
        role = (
            "masked_switch"
            if p in masks
            else "excluded_switch"
            if p in excluded
            else "replacement"
            if p in rescues
            else "unchanged"
        )
        rows.append(
            dict(
                sequence_id=p,
                baseline_retained=p in before,
                trial_retained=p in after,
                model_status=role,
                role=role,
                evidence_reference="../../junctions.tsv",
            )
        )
    _write_table(trial / "copies.tsv", rows, list(rows[0]))
    for row in changes:
        row["trial"] = "proposed"
    return dict(
        orthogroup=group,
        decision="alternative",
        reason="RNA evidence against assembled junction",
        evidence=f"trials/{group}/rescue.json",
        alignment_sha256=receipt["alternative_sha256"],
    )


def _run(args):
    """Write auditable RNA evidence and proposals without editing any input project."""
    invocation = _Invocation(args)
    _check_options(args)
    root = args.outdir.resolve()
    if root.exists() or root.is_relative_to(args.aligned.resolve()):
        raise TwigError("Choose a new RNA revision directory outside the alignment")
    signature, flags, libraries, panel, records, post, labels = _inputs(args)
    if root.is_relative_to(Path(signature["prepared"])):
        raise TwigError("Choose an RNA revision directory outside PREP")
    workers = args.workers or 1
    mask = _mask_enabled(args)
    details = dict(
        mode="rna",
        method="copy-switch-linkage-v3" if mask else "copy-switch-linkage-v2",
        mask_policy=_mask_policy() if mask else None,
        context_policy=_context_policy(),
        code_sha256={
            name: digest_file(Path(__file__).with_name(name))
            for name in ("rna_evidence.py", "rna_revision.py", "rna_mask.py")
        },
        baseline=str(args.aligned.resolve()),
        baseline_sha256=digest_file(args.aligned / "run.json"),
        libraries=str(args.rna_libraries.resolve()),
        libraries_sha256=digest_file(args.rna_libraries),
        workers=workers,
        prepared=signature["prepared"],
    )
    root.mkdir(parents=True)
    with invocation.record(root / "revision.json", details=details) as receipt:
        cases = _cases(
            flags, libraries, records, signature, labels, args.timeout, mask=mask
        )
        tasks = [(t, libraries[t], c) for t, c in cases.items()]
        observations = []
        if not tasks:
            logger.info("No eligible RNA tests for the supplied samples and families")
        if tasks:
            receipt["mafft_sha256"] = digest_file(Path(shutil.which("mafft")))
            logger.info(
                "Checking {} RNA libraries for {} samples with {} worker(s)",
                sum(len(t[1]) for t in tasks),
                len(tasks),
                workers,
            )
            if workers == 1:
                observations = [obs for task in tasks for obs in _scan(task)]
            else:
                with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
                    observations = [
                        obs for result in pool.map(_scan, tasks) for obs in result
                    ]
        _write_table(
            root / "libraries.tsv",
            observations,
            "assembly library protein_id pairs r1 r2 r1_sha256 r2_sha256 counts starts weak_links".split()
            + (["mask_spans", "mask_starts", "mask_haplotypes"] if mask else []),
        )
        by_target = defaultdict(list)
        for obs in observations:
            by_target[obs["protein_id"]].append(obs)
        changes = defaultdict(list)
        for row in flags:
            p, g = row["protein_id"], row["orthogroup"]
            if p not in by_target:
                continue
            _assess(row, by_target[p], cases[row["assembly"]][p].get("mask"))
            if row["assessment"] == "likely_assembly_artifact" and (
                p in records[g]["retained"] or row.get("replacement")
            ):
                changes[g].append(row)
        # Keep expensive read calls inspectable even if a later alignment times out.
        fields = "parent orthogroup protein_id assembly assigned_copy action left_copy right_copy sites left_alleles right_alleles left_links right_links assembled_links reciprocal_links exact_spans assessment supported_alternatives replacement trial equivalent_alternatives weak_links".split()
        if mask:
            fields.extend(
                "mask_status mask_sites mask_anchors mask_support mask_internal_differences mask_codons".split()
            )
        _write_table(root / "junctions.tsv", flags, fields)
        proposals = []
        for g, rows in changes.items():
            if proposal := _trial(
                root, args, signature, g, panel[g], records[g], post, rows
            ):
                proposals.append(proposal)
        if changes:
            _write_table(root / "junctions.tsv", flags, fields)
        _write_table(
            root / "proposals.tsv",
            proposals,
            "orthogroup decision reason evidence alignment_sha256".split(),
        )
        receipt.update(
            scanned_libraries=len(
                {(r["assembly"], r["library"]) for r in observations}
            ),
            assessments=dict(Counter(r["assessment"] for r in flags)),
            masked=sum(row.get("mask_status") == "masked" for row in flags),
            trials=len(changes),
            proposals=len(proposals),
            files={p.name: digest_file(p) for p in root.glob("*.tsv")},
        )
        logger.info(
            "RNA review | {} screened isoforms | {} trials | {} proposals in {}",
            len(flags),
            len(changes),
            len(proposals),
            root,
        )
    return root
