"""Versioned scientific settings shared by family alignment and calibration."""

import hashlib
import json
import math
from copy import deepcopy
from functools import lru_cache
from itertools import product
from pathlib import Path
from shlex import quote

from twig.cli.subcommands import (
    get_parser_align_cds,
    get_parser_align_post,
    get_parser_align_pre,
)
from twig.seqlab.enrichment_options import _method, _validate_cds, _validate_trim
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_DEFAULT_PRESET = "hybrid"
_PRESETS = {
    "hybrid": {
        "align-pre": {"trim-method": "homolog-blocks", "fragment-policy": "reviewed"},
        "align-cds": {"engine": "hybrid"},
    },
    "macse": {},
}

# Only scalar scientific options belong here. Paths, parent maps and coverage
# rules are bound to the prepared family, and execution limits belong to the run.
_OPTIONS = {
    "align-pre": (
        get_parser_align_pre,
        (
            "trim-method",
            "reuse-identical-cds",
            "fragment-policy",
            "mem-length",
            "min-homology-full",
            "min-homology-internal",
            "min-homology-coverage",
            "min-trim-length-homology-internal",
            "min-trim-length-homology-external",
            "min-retained-nt-length",
            "min-retained-seqs",
            "skip-macse-trim",
        ),
    ),
    "align-cds": (
        get_parser_align_cds,
        (
            "max-refine-iter",
            "engine",
            "backbone-strategy",
            "backbone-min-samples",
            "backbone-min-sites",
            "fallback-max-refine-iter",
            "fallback-on-enrichment-error",
            "enrichment-heap-gb",
            "enrichment-workers",
            "enrichment-method",
            "insertion-policy",
            "audit-frames",
            "traceback-mb",
        ),
    ),
    "align-post": (
        get_parser_align_post,
        (
            "edge-min-coverage",
            "edge-window-size",
            "edge-index-fallback",
            "trimal-algorithm",
            "trimal-res-overlap",
            "trimal-seq-overlap",
            "skip-trimal",
            "local-post",
            "min-pair-overlap",
            "min-retained-seqs",
            "min-retained-nt-length",
        ),
    ),
}


@lru_cache(maxsize=1)
def _defaults():
    defaults = {}
    for stage, (factory, names) in _OPTIONS.items():
        parser = factory()
        defaults[stage] = {
            key: parser.get_default(key.replace("-", "_")) for key in names
        }
    # Schema 1 profiles and the explicit MACSE preset retain their historical defaults.
    defaults["align-pre"].update(
        {"trim-method": "macse", "fragment-policy": "original"}
    )
    # Adaptive selection runs in the project driver, above the align-post parser.
    defaults["align-cds"]["engine"] = "macse"
    defaults["align-post"]["adaptive-post"] = False
    return defaults


def _value(stage, key, raw, *, cli=False):
    label = f"{stage}.{key}"
    if stage not in _OPTIONS or key not in _defaults()[stage]:
        raise TwigError(
            f"Unsupported alignment setting {label}. See twig align-calibrate --help."
        )
    kind = type(_defaults()[stage][key])
    try:
        if cli and kind is bool:
            value = {"true": True, "false": False}[raw.lower()]
        elif cli:
            value = kind(raw)
        elif type(raw) is kind or (kind is float and type(raw) is int):
            value = kind(raw)
        else:
            raise ValueError
        if kind is int:
            minimum = {
                "mem-length": 1,
                "min-homology-coverage": 1,
                "max-refine-iter": -1,
                "fallback-max-refine-iter": -1,
                "backbone-min-samples": 2,
                "backbone-min-sites": 1,
            }.get(key, 0)
            if value < minimum:
                raise ValueError
        if kind is float and not (math.isfinite(value) and 0 <= value <= 1):
            raise ValueError
        if key == "engine" and value not in {"macse", "mafft-protein", "hybrid"}:
            raise ValueError
        if key == "backbone-strategy" and value not in {"auto", "fast"}:
            raise ValueError
        if key == "enrichment-method":
            _method(value)
        if key == "fragment-policy" and value not in {
            "original",
            "reviewed",
            "reviewed-short",
        }:
            raise ValueError
        if key == "trim-method" and value not in {"macse", "homolog-blocks"}:
            raise ValueError
        if key == "trimal-algorithm" and value not in {
            "automated1",
            "gappyout",
            "strict",
            "strictplus",
        }:
            raise ValueError
    except (ValueError, KeyError, OverflowError) as error:
        raise TwigError(f"Invalid value for {label}: {raw!r}") from error
    return value


def _resolve(stages, *, preset="macse"):
    if not isinstance(stages, dict):
        raise TwigError("Expected a JSON object of stage settings")
    result = deepcopy(_defaults())
    for stage, options in _PRESETS[preset].items():
        result[stage].update(options)
    for stage, options in stages.items():
        if stage not in result or not isinstance(options, dict):
            raise TwigError(f"Invalid stage or settings object: {stage}")
        result[stage].update(
            {key: _value(stage, key, raw) for key, raw in options.items()}
        )
    pre = result["align-pre"]
    if pre["trim-method"] == "macse" and "fragment-policy" not in stages.get(
        "align-pre", {}
    ):
        # Only homolog-blocks uses the preset's reviewed fragment policy.
        pre["fragment-policy"] = _defaults()["align-pre"]["fragment-policy"]
    post = result["align-post"]
    if sum(post[k] for k in ("local-post", "skip-trimal", "adaptive-post")) > 1:
        raise TwigError("Choose one of local-post, skip-trimal or adaptive-post")
    # Preserve historical fingerprints when no recovery options are enabled.
    align = result["align-cds"]
    _validate_trim(pre)
    _validate_cds(align, evidence=pre["trim-method"] == "homolog-blocks")
    for key in ("audit-frames", "traceback-mb"):
        if not align[key]:
            align.pop(key)
    if align["enrichment-method"] == "macse":
        align.pop("enrichment-method")
    if align["insertion-policy"] == "all":
        align.pop("insertion-policy")
    if align["backbone-strategy"] == "auto":
        align.pop("backbone-strategy")
    for stage, key in (
        ("align-post", "edge-index-fallback"),
        ("align-post", "local-post"),
        ("align-post", "adaptive-post"),
        ("align-cds", "fallback-on-enrichment-error"),
        ("align-cds", "enrichment-heap-gb"),
    ):
        if not result[stage].get(key):
            result[stage].pop(key, None)
    # Serial enrichment is the default and leaves no trace in saved settings.
    if result["align-cds"].get("enrichment-workers", 1) <= 1:
        result["align-cds"].pop("enrichment-workers", None)
    return result


def _read_settings(path, *, preset=_DEFAULT_PRESET):
    if path is None:
        return _resolve({}, preset=preset)
    profile_hint = "Pass the calibration directory or an individual profile JSON."
    if path.is_dir():
        raise TwigError(f"{path} is a directory. {profile_hint}")

    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise TwigError(f"Repeated JSON setting: {key}")
            result[key] = value
        return result

    try:
        doc = json.loads(path.read_text(), object_pairs_hook=unique)
    except (ValueError, OSError) as exc:
        raise TwigError(f"Cannot read alignment profile {path}: {exc}") from exc
    if isinstance(doc, dict) and "preferred_profile" in doc:
        preferred = doc["preferred_profile"]
        if isinstance(preferred, str) and preferred:
            directory = quote(str(path.parent))
            raise TwigError(
                f"{path} is a calibration recommendation. "
                f"To use its first-ranked profile, pass --settings {directory}."
            )
        raise TwigError(f"{path} recommends no profile. {profile_hint}")
    if isinstance(doc, dict) and {"reference_setting", "settings"} <= doc.keys():
        raise TwigError(
            f"{path} describes the calibration run. "
            f"To use its recommended profile, pass --settings {quote(str(path.parent))}."
        )
    if (
        not isinstance(doc, dict)
        or set(doc) != {"schema_version", "stages"}
        or type(doc["schema_version"]) is not int
        or doc["schema_version"] != 1
    ):
        raise TwigError("Expected alignment settings with schema_version 1 and stages")
    # Schema 1 partial profiles keep their original MACSE defaults.
    return _resolve(doc["stages"])


def _calibration_profile(directory):
    """Resolve the saved winner and verify it against the frozen calibration."""
    root = directory.resolve()
    recommendation = root / "recommendation.json"
    try:
        encoded = recommendation.read_bytes()
        ranking = json.loads(encoded)
        if not isinstance(ranking, dict):
            raise TypeError("expected a recommendation object")
    except (OSError, TypeError, ValueError) as exc:
        raise TwigError(
            f"Cannot read calibration recommendation {recommendation}: {exc}"
        ) from exc
    preferred = ranking.get("preferred_profile")
    if preferred is None:
        raise TwigError(
            f"{recommendation} recommends no profile. Supply a profile JSON explicitly."
        )
    if not isinstance(preferred, str) or not preferred:
        raise TwigError(f"{recommendation}: invalid preferred_profile")
    relative = Path(preferred)
    if (
        len(relative.parts) != 2
        or relative.parts[0] != "settings"
        or relative.suffix != ".json"
    ):
        raise TwigError(
            f"{recommendation}: preferred_profile must name a JSON file in settings/"
        )
    try:
        profile = (root / relative).resolve(strict=True)
    except OSError as exc:
        raise TwigError(
            f"Cannot find recommended profile {root / relative}: {exc}"
        ) from exc
    if not profile.is_relative_to(root / "settings"):
        raise TwigError(
            f"{recommendation}: recommended profile resolves outside settings/"
        )

    try:
        calibration = json.loads((root / "calibration.json").read_text())
        recorded = _resolve(calibration["settings"][relative.stem])
        pin = ranking.get("comparison_sha256")
        if pin and digest_file(root / "comparison.tsv") != pin:
            raise TwigError(
                f"{recommendation}: comparison.tsv checksum differs from the saved ranking"
            )
        profile_sha256 = digest_file(profile)
        settings = _read_settings(profile)
        if settings != recorded or digest_file(profile) != profile_sha256:
            raise TwigError(
                f"{profile}: recommended profile differs from the saved calibration settings"
            )
    except (OSError, ValueError, KeyError, TypeError) as exc:
        raise TwigError(f"Cannot verify recommended profile {profile}: {exc}") from exc

    return settings, {
        "directory": str(root),
        "recommendation_sha256": hashlib.sha256(encoded).hexdigest(),
        "profile": str(profile),
        "profile_sha256": profile_sha256,
    }


def _grid(axes, *, preset=_DEFAULT_PRESET):
    """Expand axes in submission order so the first combination is the reference."""
    values = {}
    for axis in axes:
        dotted, sep, raw = axis.partition("=")
        stage, dot, key = dotted.partition(".")
        if not sep or not dot or (stage, key) in values:
            raise TwigError(f"Expected a distinct STAGE.OPTION=VALUE,... axis: {axis}")
        choices = [_value(stage, key, val.strip(), cli=True) for val in raw.split(",")]
        if len(set(choices)) != len(choices):
            raise TwigError(f"Repeated value in {dotted}")
        values[stage, key] = choices
    settings = {}
    seen = set()
    for combination in product(*values.values()):
        stages = {}
        for (stage, key), value in zip(values, combination, strict=True):
            stages.setdefault(stage, {})[key] = value
        post = stages.get("align-post", {})
        # Inactive trimAl axes must not multiply skip/local profiles or their votes.
        if post.get("skip-trimal") or post.get("local-post"):
            for key in list(post):
                if key.startswith("trimal-"):
                    del post[key]
        resolved = _resolve(stages, preset=preset)
        signature = json.dumps(resolved, sort_keys=True)
        if signature not in seen:
            settings[f"profile-{len(settings)+1:02}"] = resolved
            seen.add(signature)
    return settings


def _argv(options):
    args = []
    for key, value in options.items():
        if key == "adaptive-post":
            continue
        if type(value) is bool:
            if value:
                args.append("--" + key)
        else:
            args.extend(["--" + key, str(value)])
    return args
