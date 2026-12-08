"""Versioned scientific settings shared by family alignment and calibration."""

import json
import math
from copy import deepcopy
from functools import lru_cache
from itertools import product
from shlex import quote

from twig.cli.subcommands import (
    get_parser_align_cds,
    get_parser_align_post,
    get_parser_align_pre,
)
from twig.utils import TwigError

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
            "backbone-min-taxa",
            "backbone-min-sites",
            "fallback-max-refine-iter",
        ),
    ),
    "align-post": (
        get_parser_align_post,
        (
            "edge-min-coverage",
            "edge-window-size",
            "trimal-algorithm",
            "trimal-res-overlap",
            "trimal-seq-overlap",
            "skip-trimal",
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
                "backbone-min-taxa": 2,
                "backbone-min-sites": 1,
            }.get(key, 0)
            if value < minimum:
                raise ValueError
        if kind is float and not (math.isfinite(value) and 0 <= value <= 1):
            raise ValueError
        if key == "engine" and value not in {"macse", "mafft-protein", "hybrid"}:
            raise ValueError
        if key == "fragment-policy" and value not in {"original", "reviewed"}:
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
    return result


def _read_settings(path, *, preset=_DEFAULT_PRESET):
    if path is None:
        return _resolve({}, preset=preset)
    profile_hint = "Pass one profile JSON from the calibration's settings/ directory."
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
            profile = quote(str(path.parent / preferred))
            raise TwigError(
                f"{path} is a calibration recommendation. "
                f"To use its first-ranked profile, pass --settings {profile}."
            )
        raise TwigError(f"{path} recommends no profile. {profile_hint}")
    if isinstance(doc, dict) and {"reference_setting", "settings"} <= doc.keys():
        raise TwigError(
            f"{path} describes the calibration run. "
            f"Read preferred_profile in {path.parent / 'recommendation.json'}. "
            f"{profile_hint}"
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
    for i, combination in enumerate(product(*values.values()), 1):
        stages = {}
        for (stage, key), value in zip(values, combination, strict=True):
            stages.setdefault(stage, {})[key] = value
        settings[f"profile-{i:02}"] = _resolve(stages, preset=preset)
    return settings


def _argv(options):
    args = []
    for key, value in options.items():
        if type(value) is bool:
            if value:
                args.append("--" + key)
        else:
            args.extend(["--" + key, str(value)])
    return args
