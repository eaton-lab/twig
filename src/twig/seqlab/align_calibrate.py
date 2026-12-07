"""Compare alignment settings on a reproducible subset of prepared orthogroups."""

from __future__ import annotations

import csv
import json
from argparse import Namespace
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from multiprocessing import get_context

from twig.cli.subcommands import (
    get_parser_align_pre,
)
from twig.seqlab.align_post import parse_fasta_to_dict
from twig.seqlab.align_settings import _grid, _read_settings, _resolve
from twig.seqlab.family_workflow import _align_steps, _load_panel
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


def _load_settings(args):
    """Resolve all three stages for a directional grid or legacy pretrim panel."""
    if getattr(args, "vary", None):
        return _grid(args.vary), {"vary": args.vary}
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
        }, {}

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
            settings[name] = _resolve(
                {"align-pre": {k.replace("_", "-"): v for k, v in values.items()}}
            )
    if not settings or _sha256(path) != pin:
        raise TwigError(f"Pretrim grid is empty or changed: {path}")
    return settings, {"pretrim_grid": str(path), "pretrim_grid_sha256": pin}


def _trial(out, og, cds, parents, setting, settings, post_options, cache):
    destination = out / og / setting
    destination.mkdir(parents=True)
    pre = destination / "pre.nt.fa"
    aligned = destination / "aligned.nt.fa"
    post = destination / "filtered"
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
    )
    result = {
        "orthogroup": og,
        "setting": setting,
        "mem_length": settings["align-pre"]["mem-length"],
        "input": str(cds),
        "stages": stages,
    }
    (destination / "trial.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def _prefix_trials(task, *, out, post_options):
    og, (cds, parents), profiles = task
    cache = {}
    return [
        _trial(out, og, cds, parents, name, settings, post_options, cache)
        for name, settings in profiles
    ]


def _codon_support(retained, input_taxa):
    """Count each input taxon once at each fully callable aligned codon."""
    length = len(next(iter(retained.values()), "")) // 3
    coverage = [set() for _ in range(length)]
    for name, seq in retained.items():
        taxon = name.partition("__")[0]
        for i in range(length):
            if all(base in _DNA for base in seq[3 * i : 3 * i + 3].upper()):
                coverage[i].add(taxon)
    # Keep the denominator fixed across profiles. Dropping a gappy taxon must
    # not improve occupancy simply by removing it from the denominator.
    threshold = max(2, (len(input_taxa) + 1) // 2)
    shared = sum(len(taxa) >= threshold for taxa in coverage)
    occupancy = sum(map(len, coverage)) / (length * len(input_taxa)) if length else 0
    return shared, occupancy


def _recommend(rows, profiles, weight):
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
    defaults = _resolve({})
    for name, subset in by_profile.items():
        eligible = [row for row in subset if row["coverage"] == "eligible"]
        utility = None
        if name in assessable:
            utility = sum(
                weight * r["shared_codons"] / max(1, maxima[r["orthogroup"]])
                + (1 - weight) * r["taxon_codon_occupancy"]
                for r in eligible
            ) / len(subset)
        ranking.append(
            dict(
                setting=name,
                evaluable=name in assessable,
                eligible=len(eligible),
                mean_utility=round(utility, 8) if utility is not None else None,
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
    return {
        "preferred_profile": f"settings/{ties[0]}.json" if ties else None,
        "tied_best": ties,
        "shared_codon_weight": weight,
        "rule": "Exclude incomplete profiles. Maximize eligible families, then mean family utility. "
        "An ineligible family scores zero. For an eligible family, weight the fraction of its "
        "best shared-codon count across tested eligible profiles, and give the remaining weight "
        "to callable taxon-codon occupancy over all input taxa. A shared codon is callable in "
        "at least half of input taxa (rounded up, minimum two). Prefer defaults on a score tie, "
        "then grid order. This measures alignment coverage, not independent homology support.",
        "ranking": ranking,
    }


def _rerank(root, weight):
    """Verify the saved panel and return its ranking at a new weight."""
    try:
        config = json.loads((root / "calibration.json").read_text())
        profiles = config["settings"]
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
            rows = list(csv.DictReader(stream, delimiter="\t"))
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
            r["taxon_codon_occupancy"] = float(r["taxon_codon_occupancy"])
            if r["shared_codons"] < 0 or not 0 <= r["taxon_codon_occupancy"] <= 1:
                raise ValueError("invalid codon metrics")
    except (KeyError, TypeError, OSError, ValueError) as exc:
        raise TwigError(f"Cannot rank saved calibration {root}: {exc}") from exc
    return dict(_recommend(rows, profiles, weight), comparison_sha256=digest)


def _summary(out, results, reference, policy, profiles, weight):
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
            shared, occupancy = _codon_support(
                retained, {name.partition("__")[0] for name in inputs[og]}
            )
            comparisons.append(
                dict(
                    orthogroup=og,
                    setting=setting,
                    profile=f"settings/{setting}.json",
                    last_stage=last,
                    stage_status=stages[last]["status"],
                    coverage=coverage,
                    retained_copies=len(retained),
                    retained_taxa=len(taxa),
                    shared_codons=shared,
                    taxon_codon_occupancy=occupancy,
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
    recommendation = _recommend(comparisons, profiles, weight)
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
    if root := getattr(args, "rank_only", None):
        if (
            args.output
            or args.groups
            or args.sample_size
            or args.mem_lengths
            or args.pretrim_grid
            or args.vary
        ):
            raise TwigError(
                "Use --rank-only with an existing calibration and optional --shared-codon-weight"
            )
        print(json.dumps(_rerank(root, weight), indent=2))
        return
    if args.output is None:
        raise TwigError("Supply -o DIR for the new calibration")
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
                "shared_codon_weight": weight,
                "coverage_policy": policy,
            },
            indent=2,
        )
        + "\n"
    )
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
        (og, panel[og], profiles)
        for og in sorted(panel, key=lambda g: panel[g][0].stat().st_size, reverse=True)
        for profiles in prefixes.values()
    ]
    trial = partial(_prefix_trials, out=out, post_options=post)
    if args.workers == 1:
        batches = list(map(trial, tasks))
    else:
        with ProcessPoolExecutor(
            max_workers=args.workers, mp_context=get_context("spawn")
        ) as pool:
            batches = list(pool.map(trial, tasks))
    indexed = {(r["orthogroup"], r["setting"]): r for batch in batches for r in batch}
    results = [indexed[og, name] for og in panel for name in settings]
    recommendation = _summary(
        out, results, next(iter(settings)), policy, settings, weight
    )
    print(f"Wrote {len(results)} trials for {len(panel)} groups to {out}")
    if choice := recommendation["preferred_profile"]:
        print(
            f"Coverage-ranked profile: {out / choice} (see recommendation.json for ties and criteria)"
        )
    if any(
        list(r["stages"].values())[-1]["status"] not in {"completed", "rejected"}
        for r in results
    ):
        raise TwigError(
            f"Calibration contains incomplete trials. See {out / 'comparison.tsv'}"
        )
