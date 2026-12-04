"""Shared prepared-worklist validation and default family alignment stages."""

import csv
import hashlib
import json
from pathlib import Path

from twig.cli.subcommands import (
    get_parser_align_cds,
    get_parser_align_post,
    get_parser_align_pre,
)
from twig.seqlab.align_cds import run_align_cds
from twig.seqlab.align_post import run_align_post
from twig.seqlab.align_pre import run_align_pre
from twig.seqlab.orthogroup_cds import GROUP_LABEL, _sha256
from twig.utils import TwigError
from twig.utils.stages import _run_stage


def _locked_path(path, expected):
    if not path.is_file() or _sha256(path) != expected:
        raise TwigError(f"Prepared input checksum failed: {path}")
    return path


def _load_panel(args, *, all_eligible=False):
    """Select eligible groups only and use the source checksums from prepare."""
    root = args.prepared.resolve()
    receipt = json.loads((root / "prepare.json").read_text())
    export = receipt.get("orthogroups")
    if not export or not export.get("selection"):
        raise TwigError("A prepared orthogroup work list is required")
    groups = root / "orthogroups"
    selection = groups / "selection" / "eligible.tsv"
    if pin := export["selection"].get("eligible_sha256"):
        _locked_path(selection, pin)
    elif export["selection"].get("manifest_sha256"):
        _locked_path(groups / "manifest.tsv", export["selection"]["manifest_sha256"])
    with selection.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if not {"orthogroup", "members", "max_cds_bases", "sha256"} <= set(
            reader.fieldnames or []
        ):
            raise TwigError(f"Malformed prepared work list: {selection}")
        rows = {}
        for row in reader:
            og = row["orthogroup"]
            if not GROUP_LABEL.fullmatch(og or "") or og in rows:
                raise TwigError(f"Invalid or repeated group in work list: {og!r}")
            rows[og] = row
    if args.groups:
        selected = args.groups
        if len(set(selected)) != len(selected) or set(selected) - rows.keys():
            raise TwigError(
                "Request unique groups present in the prepared eligible list"
            )
    elif all_eligible:
        selected = list(rows)
    else:
        # Hash ranking is independent of eligibility-table order and never uses
        # the resulting alignment to pick test groups.
        candidates = [
            og
            for og, row in rows.items()
            if int(row["members"]) <= args.max_members
            and int(row["max_cds_bases"]) <= args.max_cds_bases
        ]
        selected = sorted(
            candidates,
            key=lambda og: hashlib.sha256(f"{args.seed}:{og}".encode()).digest(),
        )[: args.sample_size or 8]
    if not selected:
        raise TwigError("No eligible groups match this selection")

    panel = {}
    for og in selected:
        row = rows[og]
        cds = _locked_path(groups / og / "input.cds.fa", row["sha256"])
        parent_map = None
        if row.get("isoform_parent_map"):
            parent_map = _locked_path(
                groups / og / "isoform-parents.tsv", row["isoform_parent_map_sha256"]
            )
        panel[og] = (cds, parent_map)
    policy = export["selection"]
    post_options = []
    if policy.get("min_taxa_map"):
        local = receipt.get("coverage_files", {})
        rule = _locked_path(
            root / local["rule"] if local else Path(policy["min_taxa_map"]),
            policy["min_taxa_map_sha256"],
        )
        samples = _locked_path(
            root / local["samples"] if local else Path(receipt["sample_manifest"]),
            receipt["sample_manifest_sha256"],
        )
        post_options = ["--samples", str(samples), "--min-taxa-map", str(rule)]
    return panel, policy, post_options, _sha256(selection)


def _align_steps(cds, parents, pre, aligned, post, overrides, post_options):
    """Execute the same default stages in production and calibration layouts."""
    pre_options = ["-i", cds, "-o", pre]
    for flag, value in overrides.items():
        pre_options.extend(["--" + flag.replace("_", "-"), value])
    if parents:
        pre_options.extend(["--isoform-parent-map", parents])
    jobs = (
        ("align-pre", run_align_pre, get_parser_align_pre, pre_options, pre, pre),
        (
            "align-cds",
            run_align_cds,
            get_parser_align_cds,
            ["-i", pre, "-o", aligned],
            aligned,
            aligned,
        ),
        (
            "align-post",
            run_align_post,
            get_parser_align_post,
            ["-i", aligned, "-o", post, *post_options],
            post.with_suffix(".nt.fa"),
            post,
        ),
    )
    stages = {}
    for name, operation, parser, options, expected, prefix in jobs:
        status = stages[name] = _run_stage(operation, parser, options, expected, prefix)
        if (
            name == "align-pre"
            and status["status"] == "completed"
            and not expected.stat().st_size
        ):
            # align-pre can legitimately export an empty FASTA with the
            # default of zero required copies. There is nothing to align.
            status.update(status="rejected", reason="no_sequences_after_pretrim")
        if status["status"] != "completed":
            break
    return stages
