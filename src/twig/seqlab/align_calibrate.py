"""Compare pretrim settings on a reproducible subset of prepared orthogroups."""

from __future__ import annotations

import csv
import hashlib
import json
from argparse import Namespace
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from multiprocessing import get_context
from pathlib import Path
from time import monotonic

from twig.cli.subcommands import (
    get_parser_align_cds,
    get_parser_align_post,
    get_parser_align_pre,
)
from twig.seqlab.align_cds import run_align_cds
from twig.seqlab.align_post import parse_fasta_to_dict, run_align_post
from twig.seqlab.align_pre import run_align_pre
from twig.seqlab.orthogroup_cds import GROUP_LABEL, _sha256
from twig.utils import TwigError

_DNA = set("ACGT")
_INT_SETTINGS = {
    "mem_length",
    "min_homology_coverage",
    "min_trim_length_homology_internal",
    "min_trim_length_homology_external",
}
_FRACTION_SETTINGS = {"min_homology_full", "min_homology_internal"}


def _locked_path(path, expected):
    if not path.is_file() or _sha256(path) != expected:
        raise TwigError(f"Prepared input checksum failed: {path}")
    return path


def _load_panel(args):
    """Select eligible groups only and use the source checksums from prepare."""
    root = args.prepared.resolve()
    receipt = json.loads((root / "prepare.json").read_text())
    export = receipt.get("orthogroups")
    if not export or not export.get("selection"):
        raise TwigError("Calibration requires a prepared orthogroup work list")
    groups = root / "orthogroups"
    selection = groups / "selection" / "eligible.tsv"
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
        raise TwigError("No eligible groups meet the calibration sampling limits")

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
        rule = _locked_path(Path(policy["min_taxa_map"]), policy["min_taxa_map_sha256"])
        samples = _locked_path(
            Path(receipt["sample_manifest"]), receipt["sample_manifest_sha256"]
        )
        post_options = ["--samples", str(samples), "--min-taxa-map", str(rule)]
    return panel, policy, post_options, _sha256(selection)


def _load_settings(args):
    """Validate one of the bounded, named grids supported by this pilot."""
    if not args.pretrim_grid:
        mem_lengths = args.mem_lengths or [
            get_parser_align_pre().get_default("mem_length"),
            5,
        ]
        if len(set(mem_lengths)) != len(mem_lengths) or min(mem_lengths) < 1:
            raise TwigError("Use distinct positive anchor lengths")
        return {f"mem-{mem}": {"mem_length": mem} for mem in mem_lengths}, {}

    path = args.pretrim_grid.resolve()
    pin = _sha256(path)
    settings = {}
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        fields = reader.fieldnames or []
        if (
            "setting" not in fields
            or len(fields) != len(set(fields))
            or set(fields) - (_INT_SETTINGS | _FRACTION_SETTINGS | {"setting"})
        ):
            raise TwigError(f"{path}: expected setting and supported pretrim columns")
        for row in reader:
            name = row.pop("setting")
            if (
                None in row
                or None in row.values()
                or not GROUP_LABEL.fullmatch(name or "")
                or name in settings
            ):
                raise TwigError(
                    f"{path}:{reader.line_num}: invalid or repeated setting"
                )
            values = {}
            for key, field in row.items():
                if not field.strip():
                    continue
                try:
                    value = int(field) if key in _INT_SETTINGS else float(field)
                except ValueError as error:
                    raise TwigError(
                        f"{path}:{reader.line_num}: invalid {key}"
                    ) from error
                valid = value >= 1 if key in _INT_SETTINGS else 0 <= value <= 1
                if not valid:
                    raise TwigError(f"{path}:{reader.line_num}: invalid {key}")
                values[key] = value
            settings[name] = values
    if not settings or _sha256(path) != pin:
        raise TwigError(f"Pretrim grid is empty or changed: {path}")
    return settings, {"pretrim_grid": str(path), "pretrim_grid_sha256": pin}


def _run_stage(operation, parser, options, expected, prefix):
    """Distinguish a scientific rejection from an execution failure."""
    start = monotonic()
    error = None
    try:
        operation(parser().parse_args([str(option) for option in options]))
    except (TwigError, OSError, ValueError) as exc:
        error = str(exc)
    manifests = list(prefix.parent.glob(f"{prefix.name}.provenance/*/manifest.json"))
    status = (
        json.loads(manifests[0].read_text())["status"] if len(manifests) == 1 else None
    )
    if status == "completed" and not expected.is_file():
        status = "failed"
        error = f"Missing expected stage output {expected}"
    return {
        "status": status or "failed",
        "seconds": round(monotonic() - start, 2),
        "manifest": str(manifests[0]) if len(manifests) == 1 else None,
        "error": error,
    }


def _trial(out, og, cds, parents, setting, overrides, post_options):
    destination = out / og / setting
    destination.mkdir(parents=True)
    pre = destination / "pre.nt.fa"
    aligned = destination / "aligned.nt.fa"
    post = destination / "filtered"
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
    result = {
        "orthogroup": og,
        "setting": setting,
        "mem_length": overrides.get(
            "mem_length", get_parser_align_pre().get_default("mem_length")
        ),
        "input": str(cds),
        "stages": stages,
    }
    (destination / "trial.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def _summary(out, results, reference, policy):
    """Compare alignment occupancy and informative sites alongside every copy."""
    baseline = {}
    with (
        (out / "trials.tsv").open("x", newline="") as trial_stream,
        (out / "copies.tsv").open("x", newline="") as copy_stream,
    ):
        trials = csv.writer(trial_stream, delimiter="\t", lineterminator="\n")
        copies = csv.writer(copy_stream, delimiter="\t", lineterminator="\n")
        trials.writerow(
            [
                "orthogroup",
                "mem_length",
                "setting",
                "last_stage",
                "stage_status",
                "coverage",
                "copies",
                "taxa",
                "nt_columns",
                "informative_nt_sites",
                "called_nt",
                "additional_copies",
                "lost_copies",
                "same_alignment_as_reference",
            ]
        )
        copies.writerow(
            [
                "orthogroup",
                "mem_length",
                "setting",
                "sequence_id",
                "retained",
                "called_nt",
            ]
        )
        inputs = {}
        for result in results:
            og, mem = result["orthogroup"], result["mem_length"]
            setting = result["setting"]
            stages = result["stages"]
            last = next(reversed(stages))
            directory = out / og / setting
            retained = {}
            if last == "align-post" and stages[last]["status"] == "completed":
                retained = parse_fasta_to_dict(directory / "filtered.nt.fa")
            if setting == reference:
                baseline[og] = retained if stages[last]["status"] != "failed" else None
                inputs[og] = list(parse_fasta_to_dict(result["input"]))
            if retained.keys() - set(inputs[og]):
                raise TwigError(
                    f"{og}: calibration alignment introduced unexpected IDs"
                )
            taxa = {name.partition("__")[0] for name in retained}
            coverage = "unavailable"
            report = directory / "filtered.coverage.json"
            if report.is_file():
                coverage = json.loads(report.read_text())["coverage_status"]
            elif retained and policy.get("min_taxa") is not None:
                coverage = (
                    "eligible" if len(taxa) >= policy["min_taxa"] else "below_min_taxa"
                )
            informative = 0
            if retained:
                for col in zip(*retained.values(), strict=True):
                    counts = Counter(
                        base.upper() for base in col if base.upper() in _DNA
                    )
                    informative += sum(count >= 2 for count in counts.values()) >= 2
            counts = {
                name: sum(base.upper() in _DNA for base in seq)
                for name, seq in retained.items()
            }
            copies.writerows(
                (
                    og,
                    mem,
                    setting,
                    name,
                    "" if stages[last]["status"] == "failed" else int(name in counts),
                    counts.get(name, ""),
                )
                for name in inputs[og]
            )
            comparable = baseline[og] is not None and stages[last]["status"] != "failed"
            trials.writerow(
                [
                    og,
                    mem,
                    setting,
                    last,
                    stages[last]["status"],
                    coverage,
                    len(retained),
                    len(taxa),
                    len(next(iter(retained.values()), "")),
                    informative,
                    sum(counts.values()),
                    len(retained.keys() - baseline[og].keys()) if comparable else "",
                    len(baseline[og].keys() - retained.keys()) if comparable else "",
                    retained == baseline[og] if comparable else "",
                ]
            )


def run_align_calibrate(args: Namespace) -> None:
    """Run candidate pretrim settings through the complete Twig alignment workflow.

    Args
    ----
    args : argparse.Namespace
        Existing prepare output, sampling or explicit group choices, ordered
        candidate settings, worker count, and a new calibration directory.

    Returns
    -------
    None
        Writes per-trial evidence plus comparative alignment and copy tables.

    Raises
    ------
    TwigError
        If the selection, checksums or trial configuration are invalid.
    OSError
        If files cannot be accessed or created.
    """
    if (
        args.workers < 1
        or args.max_members < 1
        or args.max_cds_bases < 1
        or (args.sample_size is not None and args.sample_size < 1)
    ):
        raise TwigError("Use positive worker and sampling counts")
    try:
        settings, grid_source = _load_settings(args)
        panel, policy, post, selector_pin = _load_panel(args)
        out = args.output.resolve()
        out.mkdir()
    except (KeyError, OSError, ValueError) as error:
        raise TwigError(str(error)) from error

    (out / "calibration.json").write_text(
        json.dumps(
            {
                "prepared": str(args.prepared.resolve()),
                "eligible_sha256": selector_pin,
                "groups": list(panel),
                "settings": settings,
                "reference_setting": next(iter(settings)),
                **grid_source,
                "seed": args.seed,
                "workers": args.workers,
                "coverage_policy": policy,
            },
            indent=2,
        )
        + "\n"
    )
    combinations = [
        (out, og, *panel[og], name, settings[name], post)
        for og, name in product(panel, settings)
    ]
    if args.workers == 1:
        results = [_trial(*values) for values in combinations]
    else:
        with ProcessPoolExecutor(
            max_workers=args.workers, mp_context=get_context("spawn")
        ) as pool:
            jobs = [pool.submit(_trial, *values) for values in combinations]
            results = [job.result() for job in jobs]
    _summary(out, results, next(iter(settings)), policy)
    print(f"Wrote {len(results)} trials for {len(panel)} groups to {out}")
