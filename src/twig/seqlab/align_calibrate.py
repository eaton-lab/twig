"""Compare alignment settings on a reproducible subset of prepared orthogroups."""

from __future__ import annotations

import csv
import json
from argparse import Namespace
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stderr, redirect_stdout
from functools import partial
from multiprocessing import get_context
from pathlib import Path
from time import monotonic

from loguru import logger

from twig.cli.subcommands import get_parser_align_pre
from twig.seqlab.align_post import parse_fasta_to_dict
from twig.seqlab.align_settings import _DEFAULT_PRESET, _grid, _read_settings, _resolve
from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab.enrichment_options import _validate_trim
from twig.seqlab.family_workflow import _align_steps, _load_panel
from twig.seqlab.orthogroup_cds import GROUP_LABEL, _sha256
from twig.seqlab.post_metrics import _DNA, _codon_support, _informative_sites, _utility
from twig.utils import TwigError, set_log_level
from twig.utils.provenance_schema import _atomic_json, _now
from twig.utils.legacy import DictReader

_INT_SETTINGS = {
    "mem_length",
    "min_homology_coverage",
    "min_trim_length_homology_internal",
    "min_trim_length_homology_external",
}
_FRACTION_SETTINGS = {"min_homology_full", "min_homology_internal"}


def _load_settings(args):
    """Resolve all three stages for a directional grid or legacy pretrim panel."""
    preset = getattr(args, "preset", None)
    if args.mem_lengths or args.pretrim_grid:
        if preset == "hybrid":
            raise TwigError("MACSE pretrim options require --preset macse")
        preset = "macse"
    preset = preset or _DEFAULT_PRESET
    metadata = {"preset": preset}
    paired = getattr(args, "compare_guarded", False)
    if paired and preset != "hybrid":
        raise TwigError("--compare-guarded requires the hybrid preset")
    if getattr(args, "vary", None) or preset == "hybrid":
        axes = list(
            args.vary
            or [
                "align-pre.min-homology-coverage=3,2",
                "align-cds.backbone-min-sites=25,40",
                "align-post.trimal-algorithm=automated1,gappyout,strict",
            ]
        )
        if paired:
            if any(
                axis.startswith("align-cds.enrichment-method=")
                or (
                    axis.startswith("align-cds.engine=")
                    and axis != "align-cds.engine=hybrid"
                )
                for axis in axes
            ):
                raise TwigError(
                    "--compare-guarded requires hybrid and sets the enrichment-method axis"
                )
            axes.append("align-cds.enrichment-method=macse,guarded")
            metadata["compare_guarded"] = True
        profiles = _grid(axes, preset=preset)
        if not args.vary:
            # Preserve the IDs of the original trimAl grid and compare each
            # alternative exactly once on every upstream alignment.
            upstream = [a for a in axes if not a.startswith("align-post.")]
            for method in ("adaptive-post", "local-post"):
                for profile in _grid(
                    [*upstream, f"align-post.{method}=true"], preset=preset
                ).values():
                    profiles[f"profile-{len(profiles)+1:02}"] = profile
            metadata["additional_filters"] = ["adaptive-post", "local-post"]
        return profiles, {**metadata, "vary": axes}
    if not args.pretrim_grid:
        mem_lengths = args.mem_lengths or [
            get_parser_align_pre().get_default("mem_length"),
            5,
        ]
        if len(set(mem_lengths)) != len(mem_lengths) or min(mem_lengths) < 1:
            raise TwigError("Use distinct positive anchor lengths")
        return {
            f"mem-{mem}": _resolve({"align-pre": {"mem-length": mem}})
            for mem in mem_lengths
        }, metadata

    path = args.pretrim_grid.resolve()
    pin = _sha256(path)
    settings = {}
    with path.open(newline="") as stream:
        reader = DictReader(stream, delimiter="\t")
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
            settings[name] = _resolve(
                {"align-pre": {k.replace("_", "-"): v for k, v in values.items()}}
            )
    if not settings or _sha256(path) != pin:
        raise TwigError(f"Pretrim grid is empty or changed: {path}")
    return settings, {
        **metadata,
        "pretrim_grid": str(path),
        "pretrim_grid_sha256": pin,
    }


def _trial(
    out,
    og,
    cds,
    parents,
    setting,
    settings,
    post_options,
    cache,
    assembly_map=None,
    locus=None,
    adaptive_policy=None,
):
    destination = out / og / setting
    destination.mkdir(parents=True)
    pre = destination / "pre.nt.fa"
    aligned = destination / "aligned.nt.fa"
    post = destination / "filtered"
    # Each underlying CLI binds its logger to stderr. Keep its diagnostics
    # beside the family evidence so parallel workers do not interleave output.
    try:
        with (
            (destination / "stages.log").open("x") as log,
            redirect_stderr(log),
            redirect_stdout(log),
        ):
            stages = _align_steps(
                cds,
                parents,
                pre,
                aligned,
                post,
                {},
                post_options,
                settings=settings,
                cache=cache,
                adaptive_policy=adaptive_policy,
                locus=locus,
                assembly_map=assembly_map,
            )
    finally:
        # The last stage leaves Loguru bound to its stream, including in serial runs.
        set_log_level("INFO")
    result = {
        "orthogroup": og,
        "setting": setting,
        "mem_length": settings["align-pre"]["mem-length"],
        "input": str(cds),
        "stages": stages,
    }
    (destination / "trial.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def _prefix_trials(task, *, out, post_options, policy):
    assembly_map = policy.get("assembly_map")
    og, (cds, parents), profiles, evidence = task
    locus = None
    if evidence:
        from twig.seqlab.family_workflow import _locked_path

        path = _locked_path(
            out / "locus-inputs" / og / "evidence.json", evidence["sha256"]
        )
        locus = dict(path=str(path), prepared=str(cds.parents[2]))
    cache = {}
    return [
        _trial(
            out,
            og,
            cds,
            parents,
            name,
            settings,
            post_options,
            cache,
            **({"assembly_map": assembly_map} if assembly_map else {}),
            **({"locus": locus} if locus else {}),
            **(
                {"adaptive_policy": policy}
                if settings["align-post"].get("adaptive-post")
                else {}
            ),
        )
        for name, settings in profiles
    ]


def _filter(profile):
    post = profile.get("align-post", {})
    for name in ("adaptive-post", "local-post", "skip-trimal"):
        if post.get(name):
            return name.split("-")[0]
    return "trimal"


def _recommend(rows, profiles, weight, *, preset="macse"):
    """Rank complete profiles by eligible families, then equal-family utility."""
    by_profile = {name: [] for name in profiles}
    for row in rows:
        by_profile[row["setting"]].append(row)
    assessable = {
        name
        for name, subset in by_profile.items()
        if subset
        and all(r["stage_status"] in {"completed", "rejected"} for r in subset)
    }
    maxima = {}
    for row in rows:
        if row["setting"] in assessable and row["coverage"] == "eligible":
            group = row["orthogroup"]
            maxima[group] = max(maxima.get(group, 0), row["shared_codons"])
    ranking = []
    defaults = _resolve({}, preset=preset)
    for name, subset in by_profile.items():
        eligible = [row for row in subset if row["coverage"] == "eligible"]
        times = [r.get("estimated_serial_seconds") for r in subset]
        utility = None
        if name in assessable:
            utility = sum(
                _utility(
                    r["shared_codons"],
                    maxima[r["orthogroup"]],
                    r["assembly_codon_occupancy"],
                    weight,
                )
                for r in eligible
            ) / len(subset)
        ranking.append(
            dict(
                setting=name,
                post_filter=_filter(profiles[name]),
                engine=profiles[name].get("align-cds", {}).get("engine", "macse"),
                enrichment=profiles[name]
                .get("align-cds", {})
                .get("enrichment-method", "macse")
                if profiles[name].get("align-cds", {}).get("engine") == "hybrid"
                else None,
                evaluable=name in assessable,
                eligible=len(eligible),
                mean_utility=round(utility, 8) if utility is not None else None,
                estimated_serial_seconds=(
                    round(sum(map(float, times)), 2)
                    if times and all(t not in (None, "") for t in times)
                    else None
                ),
                default=profiles[name] == defaults,
            )
        )
    ranking.sort(
        key=lambda r: (r["evaluable"], r["eligible"], r["mean_utility"], r["default"]),
        reverse=True,
    )
    first = ranking[0]
    ties = [
        r["setting"]
        for r in ranking
        if r["evaluable"]
        and first["eligible"]
        and (r["eligible"], r["mean_utility"])
        == (first["eligible"], first["mean_utility"])
    ]

    # Use the same cross-engine normalization and tie order as the study-wide
    # ranking. Scoring each engine in isolation changes the shared-codon denominator.
    def best_by(key):
        winners = {}
        for row in ranking:
            engine = row[key]
            if engine is None:
                continue
            best = winners.setdefault(
                engine, {"preferred_profile": None, "tied_best": []}
            )
            if not row["evaluable"] or not row["eligible"]:
                continue
            if best["preferred_profile"] is None:
                best.update(
                    preferred_profile=f"settings/{row['setting']}.json",
                    eligible=row["eligible"],
                    mean_utility=row["mean_utility"],
                    estimated_serial_seconds=row["estimated_serial_seconds"],
                )
            if (row["eligible"], row["mean_utility"]) == (
                best["eligible"],
                best["mean_utility"],
            ):
                best["tied_best"].append(row["setting"])
        return winners

    return {
        "preferred_profile": f"settings/{ties[0]}.json" if ties else None,
        "by_engine": best_by("engine"),
        "by_filter": best_by("post_filter"),
        "score_scope": "Coverage and occupancy only. Homology and selection accuracy require independent validation.",
        "by_enrichment": best_by("enrichment"),
        "tied_best": ties,
        "shared_codon_weight": weight,
        "rule": "Exclude incomplete profiles. Maximize eligible families, then mean family utility. "
        "An ineligible family scores zero. For an eligible family, weight the fraction of its "
        "best shared-codon count across tested eligible profiles, and give the remaining weight "
        "to callable assembly-codon occupancy over all input samples. A shared codon is callable in "
        "at least half of input samples (rounded up, minimum two). Prefer preset defaults on a score tie, "
        "then grid order. This measures alignment coverage, not independent homology support.",
        "ranking": ranking,
    }


def _rerank(root, weight):
    """Verify the saved panel and return its ranking at a new weight."""
    try:
        config = json.loads((root / "calibration.json").read_text())
        # Earlier schema-1 calibrations omit hybrid routing controls whose
        # historical values are still the defaults when replayed.
        profiles = {
            name: _resolve(profile) for name, profile in config["settings"].items()
        }
        if not profiles or not config["groups"]:
            raise TwigError("Empty calibration panel")
        for name, profile in profiles.items():
            if (
                not GROUP_LABEL.fullmatch(name)
                or _read_settings(root / "settings" / f"{name}.json") != profile
            ):
                raise TwigError(f"Calibration profile changed: {name}")
        table = root / "comparison.tsv"
        saved = json.loads((root / "recommendation.json").read_text())
        digest = _sha256(table)
        if "comparison_sha256" in saved and saved["comparison_sha256"] != digest:
            raise TwigError(
                "Calibration comparison.tsv checksum differs from the saved ranking"
            )
        with table.open(newline="") as stream:
            rows = list(DictReader(stream, delimiter="\t"))
        expected = {(g, name) for g in config["groups"] for name in profiles}
        if (
            len(rows) != len(expected)
            or {(r["orthogroup"], r["setting"]) for r in rows} != expected
        ):
            raise TwigError(
                "Calibration comparison.tsv has missing, repeated or unexpected trials"
            )
        for r in rows:
            r["shared_codons"] = int(r["shared_codons"])
            r["assembly_codon_occupancy"] = float(r["assembly_codon_occupancy"])
            if r["shared_codons"] < 0 or not 0 <= r["assembly_codon_occupancy"] <= 1:
                raise ValueError("invalid codon metrics")
        ranking = _recommend(
            rows, profiles, weight, preset=config.get("preset", "macse")
        )
    except (KeyError, TypeError, OSError, ValueError) as exc:
        raise TwigError(f"Cannot rank saved calibration {root}: {exc}") from exc
    return dict(ranking, comparison_sha256=digest)


def _setting_use(stage, key, profile, stages, engine):
    """Report confirmed applicability, distinguishing incomplete evidence from inactivity."""
    receipt = stages.get(stage)
    if receipt is None:
        return "inactive"
    if receipt["status"] != "completed":
        return "unassessed"
    options = profile[stage]
    active = True
    if stage == "align-post" and key == "edge-index-fallback":
        if not receipt.get("manifest"):
            return "unassessed"
        events = Path(receipt["manifest"]).with_name("events.jsonl")
        if not events.is_file():
            return "unassessed"
        with events.open() as stream:
            active = any(
                json.loads(line).get("action") == "codon_bounds" for line in stream
            )
    elif stage == "align-cds":
        mode = options["engine"]
        if key == "insertion-policy":
            if options.get("enrichment-method") != "independent-local":
                return "inactive"
            if engine is None:
                return "unassessed"
            active = "merge" in engine.get("seconds", {}) or (
                options[key] == "checked" and engine.get("checked_paths", 0) > 0
            )
            return "exercised" if active else "inactive"
        if key == "backbone-strategy":
            if mode == "macse":
                return "inactive"
            if engine is None:
                return "unassessed"
            return (
                "exercised" if "backbone" in engine.get("seconds", {}) else "inactive"
            )
        if key == "audit-frames":
            if engine is None or "frame_audit" not in engine:
                return "unassessed"
            return "exercised" if engine["frame_audit"]["copies"] else "inactive"
        if key == "traceback-mb":
            if engine is None:
                return "unassessed"
            return (
                "exercised"
                if any("anchor" in row for row in engine.get("placements", {}).values())
                else "inactive"
            )
        if key == "enrichment-method":
            if engine is None:
                return "unassessed"
            return (
                "exercised"
                if any(
                    k in engine.get("seconds", {})
                    for k in ("add", "addfragments", "enrichment", "local_frame")
                )
                else "inactive"
            )
        if key == "enrichment-heap-gb":
            if not options.get(key):
                return "inactive"
            if engine is None:
                return "unassessed"
            return (
                "exercised"
                if engine.get("used") == "mafft+enrichAlignment"
                or str(engine.get("fallback")).startswith("enrichment_")
                else "inactive"
            )
        if key == "fallback-on-enrichment-error":
            if engine is None:
                return "unassessed"
            return (
                "exercised"
                if engine["fallback"] == "enrichment_backend_failed"
                else "inactive"
            )
        if key in {
            "backbone-min-samples",
            "backbone-min-sites",
            "fallback-max-refine-iter",
        }:
            if mode != "hybrid":
                return "inactive"
            if engine is None:
                return "unassessed"
            if key == "fallback-max-refine-iter":
                active = engine["fallback"] is not None
            else:
                flag = (
                    "backbone_assembly_check"
                    if key == "backbone-min-samples"
                    else "backbone_site_check"
                )
                if flag not in engine:
                    return "unassessed"
                active = engine[flag]
        elif key == "max-refine-iter":
            active = mode == "macse"
    elif stage == "align-post" and key.startswith("trimal-"):
        active = not (options["skip-trimal"] or options.get("local-post"))
    elif stage == "align-pre":
        if key == "fragment-policy":
            active = options["trim-method"] == "homolog-blocks"
        elif key in {"reuse-identical-cds", "skip-macse-trim"}:
            active = options["trim-method"] == "macse"
        elif key.startswith(("min-homology", "min-trim-length")) or key == "mem-length":
            active = not options["skip-macse-trim"]
    return "exercised" if active else "inactive"


def _write_usage(out, results, profiles):
    """Count families per profile using the original engine receipt for reused alignments."""
    # The default strategy is omitted from saved profiles for checkpoint stability.
    # Restore it only in the comparison so both sides of the axis are visible.
    if any("backbone-strategy" in p["align-cds"] for p in profiles.values()):
        profiles = {
            name: {
                **p,
                "align-cds": {"backbone-strategy": "auto", **p["align-cds"]},
            }
            for name, p in profiles.items()
        }
    if any("insertion-policy" in p["align-cds"] for p in profiles.values()):
        profiles = {
            name: {**p, "align-cds": {"insertion-policy": "all", **p["align-cds"]}}
            for name, p in profiles.items()
        }
    if any("local-post" in p["align-post"] for p in profiles.values()):
        profiles = {
            name: {**p, "align-post": {"local-post": False, **p["align-post"]}}
            for name, p in profiles.items()
        }
    if any("adaptive-post" in p["align-post"] for p in profiles.values()):
        profiles = {
            name: {**p, "align-post": {"adaptive-post": False, **p["align-post"]}}
            for name, p in profiles.items()
        }
    counts = Counter()
    for trial in results:
        name = trial["setting"]
        profile = profiles[name]
        aligned = out / trial["orthogroup"] / name / "aligned.nt.fa"
        engine_path = Path(str(aligned.resolve()) + ".engine.json")
        engine = json.loads(engine_path.read_text()) if engine_path.is_file() else None
        for stage, options in profile.items():
            for key in options:
                state = _setting_use(stage, key, profile, trial["stages"], engine)
                counts[name, stage, key, state] += 1
    with (out / "setting-usage.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        states = ("exercised", "inactive", "unassessed")
        writer.writerow(("profile", "setting", "value", *states, "post_filter"))
        for name, profile in profiles.items():
            for stage, options in profile.items():
                for key, value in options.items():
                    writer.writerow(
                        (
                            name,
                            f"{stage}.{key}",
                            value,
                            *(counts[name, stage, key, s] for s in states),
                            _filter(profile),
                        )
                    )


def _summary(out, results, reference, policy, profiles, weight, preset):
    """Compare alignment occupancy and informative sites alongside every copy."""
    baseline = {}
    comparisons = []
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
                "samples",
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
            samples = {_sample_assembly(n, policy) for n in retained}
            coverage = "unavailable"
            report = directory / "filtered.coverage.json"
            if report.is_file():
                coverage = json.loads(report.read_text())["coverage_status"]
            elif retained and policy.get("min_samples") is not None:
                coverage = (
                    "eligible"
                    if len(samples) >= policy["min_samples"]
                    else "below_min_samples"
                )
            informative = _informative_sites(retained)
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
                    len(samples),
                    len(next(iter(retained.values()), "")),
                    informative,
                    sum(counts.values()),
                    len(retained.keys() - baseline[og].keys()) if comparable else "",
                    len(baseline[og].keys() - retained.keys()) if comparable else "",
                    retained == baseline[og] if comparable else "",
                ]
            )
            shared, occupancy = _codon_support(
                retained,
                {name.partition("__")[0] for name in inputs[og]},
                policy.get("assembly_map"),
            )
            comparisons.append(
                dict(
                    orthogroup=og,
                    setting=setting,
                    profile=f"settings/{setting}.json",
                    post_filter=_filter(profiles[setting]),
                    reused_configured=stages.get("align-post", {}).get(
                        "reused_configured", ""
                    ),
                    adaptive_choice=stages.get("align-post", {}).get("selected") or "",
                    frame_markers=sum(seq.count("!") for seq in retained.values())
                    if retained
                    else "",
                    last_stage=last,
                    stage_status=stages[last]["status"],
                    coverage=coverage,
                    retained_copies=len(retained),
                    retained_samples=len(samples),
                    shared_codons=shared,
                    assembly_codon_occupancy=occupancy,
                    informative_nt_sites=informative,
                    additional_ids=",".join(
                        sorted(retained.keys() - baseline[og].keys())
                    )
                    if comparable
                    else "",
                    lost_ids=",".join(sorted(baseline[og].keys() - retained.keys()))
                    if comparable
                    else "",
                    executed_seconds=round(
                        sum(stage.get("seconds", 0) for stage in stages.values()), 2
                    ),
                    estimated_serial_seconds=round(
                        sum(
                            stage.get("source_seconds", stage.get("seconds")) or 0
                            for stage in stages.values()
                        ),
                        2,
                    ),
                    reused_stages=",".join(
                        name for name, stage in stages.items() if "reused_from" in stage
                    ),
                    nt_sha256=_sha256(directory / "filtered.nt.fa") if retained else "",
                    aa_sha256=_sha256(directory / "filtered.aa.fa")
                    if (directory / "filtered.aa.fa").is_file()
                    else "",
                )
            )
    with (out / "comparison.tsv").open("x", newline="") as dest:
        writer = csv.DictWriter(
            dest, fieldnames=comparisons[0], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(comparisons)
    recommendation = _recommend(comparisons, profiles, weight, preset=preset)
    recommendation["comparison_sha256"] = _sha256(out / "comparison.tsv")
    (out / "recommendation.json").write_text(
        json.dumps(recommendation, indent=2) + "\n"
    )
    return recommendation


def run_align_calibrate(args: Namespace) -> None:
    """Compare scientific settings through the complete Twig alignment workflow.

    Args
    ----
    args : argparse.Namespace
        Existing prepare output, sampling or explicit group choices, ordered
        candidate settings, worker count, and a new calibration directory.

    Returns
    -------
    None
        Writes per-trial evidence, resolved profiles, comparison tables and a panel ranking.

    Raises
    ------
    TwigError
        If inputs or settings are invalid or a backend trial fails.
    OSError
        If files cannot be accessed or created.
    """
    started = monotonic()
    started_at = _now()
    set_log_level("INFO")
    rank_only = getattr(args, "rank_only", None)
    if rank_only:
        logger.info("Ranking saved calibration in {}", rank_only)
    else:
        logger.info(
            "Starting alignment calibration from {} in {}", args.prepared, args.output
        )
    if (
        args.workers < 1
        or args.max_members < 1
        or args.max_cds_bases < 1
        or (args.sample_size is not None and args.sample_size < 1)
    ):
        raise TwigError("Use positive worker and sampling counts")
    weight = getattr(args, "shared_codon_weight", 0.5)
    if not 0 <= weight <= 1:
        raise TwigError("--shared-codon-weight must be between zero and one")
    if rank_only:
        if (
            args.output
            or getattr(args, "reference_map", None)
            or args.groups
            or args.sample_size
            or args.mem_lengths
            or args.pretrim_grid
            or args.vary
            or getattr(args, "compare_guarded", False)
            or getattr(args, "preset", None)
        ):
            raise TwigError(
                "Use --rank-only with an existing calibration and optional --shared-codon-weight"
            )
        ranking = _rerank(rank_only, weight)
        logger.info("Ranking complete at shared-codon weight {:g}", weight)
        print(json.dumps(ranking, indent=2))
        return
    from twig.seqlab.locus_evidence import _discover

    args.reference_map = _discover(args.prepared, getattr(args, "reference_map", None))
    if args.output is None:
        raise TwigError("Supply -o DIR for the new calibration")
    try:
        settings, grid_source = _load_settings(args)
        logger.info("Selecting eligible families and verifying prepared inputs")
        panel, policy, post, selector_pin = _load_panel(args)
        for profile in settings.values():
            if profile["align-pre"].get("reuse-identical-cds"):
                _validate_trim(
                    profile["align-pre"],
                    parents=all(parents for _, parents in panel.values()),
                )
        out = args.output.resolve()
        out.mkdir()
    except (KeyError, OSError, ValueError) as error:
        raise TwigError(str(error)) from error

    if args.sample_size and len(panel) < args.sample_size:
        logger.warning(
            "Requested {} families. {} meet the size and coverage limits.",
            args.sample_size,
            len(panel),
        )
    path = out / "calibration.json"
    receipt = {
        "prepared": str(args.prepared.resolve()),
        "eligible_sha256": selector_pin,
        "groups": list(panel),
        "settings": settings,
        "reference_setting": next(iter(settings)),
        **grid_source,
        "seed": args.seed,
        "workers": args.workers,
        "shared_codon_weight": weight,
        "coverage_policy": policy,
        "command": getattr(args, "_command", None),
        "started_at": started_at,
        "finished_at": None,
        "elapsed_seconds": None,
        "status": "running",
        "trials_planned": len(panel) * len(settings),
        "trials_recorded": 0,
    }
    _atomic_json(path, receipt)
    status = "failed"
    try:
        if directory := getattr(args, "reference_map", None):
            from twig.seqlab.locus_evidence import _freeze

            panel, receipt["locus_evidence"] = _freeze(
                out, args.prepared, panel, policy, directory, False
            )
            _atomic_json(path, receipt)
        _run_trials(out, panel, post, receipt)
        status = "completed"
    except KeyboardInterrupt:
        status = "interrupted"
        raise
    finally:
        receipt.update(
            status=status,
            finished_at=_now(),
            elapsed_seconds=round(monotonic() - started, 3),
        )
        _atomic_json(path, receipt)
        logger.info(
            "Calibration {} in {:.2f}s ({} of {} trials recorded)",
            status,
            receipt["elapsed_seconds"],
            receipt["trials_recorded"],
            receipt["trials_planned"],
        )


def _frame_changes(out, groups, profiles, destination):
    """Keep both placements when paired raw alignments disagree on a frame marker."""
    from twig.locus.annotation import _unique_fasta
    from twig.seqlab.frame_audit import _markers

    changes = Counter()
    with destination.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "orthogroup",
                "standard",
                "guarded",
                "copy",
                "change",
                "standard_markers",
                "guarded_markers",
            )
        )
        # The paired grid expands the enrichment axis last. A different
        # post-filter can point to exactly the same two raw alignments.
        seen = set()
        names = iter(profiles)
        for standard, guarded in zip(names, names, strict=True):
            for g in groups:
                paths = tuple(
                    (out / g / p / "aligned.nt.fa").resolve()
                    for p in (standard, guarded)
                )
                if paths in seen:
                    continue
                seen.add(paths)
                if not all(path.is_file() for path in paths):
                    writer.writerow((g, standard, guarded, "", "unassessed", "", ""))
                    changes["unassessed"] += 1
                    continue
                rows = []
                for path in paths:
                    meta = json.loads(Path(str(path) + ".engine.json").read_text())
                    if _sha256(path) != meta["output_sha256"]:
                        raise TwigError(f"Changed calibration alignment: {path}")
                    rows.append(
                        (
                            meta["input_sha256"],
                            {
                                n: list(_markers(seq))
                                for n, seq in _unique_fasta(path)
                                if "!" in seq
                            },
                        )
                    )
                if rows[0][0] != rows[1][0]:
                    raise TwigError(
                        f"Cannot compare different pretrimmed inputs for {g}"
                    )
                a, b = rows[0][1], rows[1][1]
                for name in sorted(a.keys() | b.keys()):
                    old, new = a.get(name, []), b.get(name, [])
                    if old == new:
                        continue
                    change = (
                        "standard_only"
                        if not new
                        else "guarded_only"
                        if not old
                        else "different"
                    )
                    writer.writerow(
                        (
                            g,
                            standard,
                            guarded,
                            name,
                            change,
                            json.dumps(old),
                            json.dumps(new),
                        )
                    )
                    changes[change] += 1
    return dict(changes)


def _run_trials(out, panel, post, receipt):
    """Run the frozen calibration panel and publish comparison and ranking tables."""
    settings = receipt["settings"]
    workers = receipt["workers"]
    (out / "settings").mkdir()
    prefixes = {}
    for name, profile in settings.items():
        (out / "settings" / f"{name}.json").write_text(
            json.dumps({"schema_version": 1, "stages": profile}, indent=2) + "\n"
        )
        key = tuple(sorted(profile["align-pre"].items()))
        prefixes.setdefault(key, []).append((name, profile))
    # Schedule larger families early while keeping all consumers of a pretrim
    # in one worker. Nothing is reused across families or calibration runs.
    tasks = [
        (
            og,
            panel[og],
            profiles,
            receipt.get("locus_evidence", {}).get("groups", {}).get(og),
        )
        for og in sorted(panel, key=lambda g: panel[g][0].stat().st_size, reverse=True)
        for profiles in prefixes.values()
    ]
    total = receipt["trials_planned"]
    logger.info(
        "Calibration grid (families × profiles): {} × {}. Trials: {}. Preset: {}. Workers: {}.",
        len(panel),
        len(settings),
        total,
        receipt["preset"],
        workers,
    )
    if axes := receipt.get("vary"):
        logger.info("Varying {}", ", ".join(axes))
    if extra := receipt.get("additional_filters"):
        logger.info("Also comparing {} per raw alignment", ", ".join(extra))
    # Count finished trials in arrival order. Sort by panel and profile again
    # before scoring so process scheduling cannot affect ties or output order.
    indexed = {}
    quarter = -1

    def collect(batch):
        nonlocal quarter
        for result in batch:
            indexed[result["orthogroup"], result["setting"]] = result
        receipt["trials_recorded"] = len(indexed)
        current = len(indexed) * 4 // total
        if current > quarter:
            logger.info("Trials recorded: {}/{}", len(indexed), total)
            quarter = current

    trial = partial(
        _prefix_trials,
        out=out,
        post_options=post,
        policy=receipt["coverage_policy"],
    )
    if workers == 1:
        for task in tasks:
            collect(trial(task))
    else:
        with ProcessPoolExecutor(
            max_workers=workers, mp_context=get_context("spawn")
        ) as pool:
            futures = [pool.submit(trial, task) for task in tasks]
            for future in as_completed(futures):
                collect(future.result())
    results = [indexed[og, name] for og in panel for name in settings]
    outcomes = Counter(next(reversed(r["stages"].values()))["status"] for r in results)
    receipt["trial_outcomes"] = dict(outcomes)
    logger.info(
        "Summarizing {} trials ({})",
        len(results),
        ", ".join(f"{count} {status}" for status, count in sorted(outcomes.items())),
    )
    from twig.seqlab.calibration_reuse import _write_reuse

    reuse = out / "operation-reuse.tsv"
    receipt["reused_operations"] = _write_reuse(reuse, results)
    receipt["operation_reuse_sha256"] = _sha256(reuse)
    logger.info(
        "Reused {} backend operations across profiles. See operation-reuse.tsv",
        receipt["reused_operations"],
    )
    _write_usage(out, results, settings)
    if receipt.get("compare_guarded"):
        path = out / "frame-changes.tsv"
        receipt["frame_changes"] = _frame_changes(out, panel, settings, path)
        receipt["frame_changes_sha256"] = _sha256(path)
        logger.info(
            "Frame changes by profile pair in frame-changes.tsv: {}",
            receipt["frame_changes"],
        )
    recommendation = _summary(
        out,
        results,
        receipt["reference_setting"],
        receipt["coverage_policy"],
        settings,
        receipt["shared_codon_weight"],
        receipt["preset"],
    )
    logger.info(
        "Wrote comparison.tsv, setting-usage.tsv and recommendation.json to {}", out
    )
    print(f"Wrote {len(results)} trials for {len(panel)} groups to {out}")
    if outcomes.keys() - {"completed", "rejected"}:
        raise TwigError(
            f"Calibration contains incomplete trials. See {out / 'comparison.tsv'}"
        )
    if choice := recommendation["preferred_profile"]:
        if evidence := receipt.get("locus_evidence"):
            print(
                f"Reference placements pinned from {evidence['reference_map']['directory']}"
            )
        print(
            f"Coverage-ranked profile: {out / choice}\n"
            "Pass that profile file to twig align --settings and use a new -o directory. "
            "See recommendation.json for the ranking and any ties."
        )
        for engine, best in recommendation["by_engine"].items():
            if profile := best["preferred_profile"]:
                print(
                    f"Best tested for {engine}: {profile} ({best['eligible']}/{len(panel)} families eligible)"
                )
        methods = recommendation["by_enrichment"]
        if len(methods) > 1:
            for method, best in methods.items():
                if profile := best["preferred_profile"]:
                    print(
                        f"Best hybrid placement for {method}: {profile} ({best['eligible']}/{len(panel)} families eligible)"
                    )
            print(
                "Compare frame markers separately. Coverage scores do not measure their accuracy."
            )
    else:
        print(
            "No profile retained an eligible family. See comparison.tsv for coverage and stage outcomes."
        )
