"""Shared option validation for the alignment CLI and scientific profiles."""

import argparse

from twig.utils.exceptions import TwigError

TERMINAL_MODES = ("terminals", "paralog-terminals")
LOCAL_METHODS = ("guarded", "independent-local")
ENRICHMENT_METHODS = ("macse", *LOCAL_METHODS)
_RETIRED = {"adaptive", "adaptive-evidence", "local-frame", "independent"}
_HYBRID_DEFAULTS = {
    "backbone-min-samples": 3,
    "backbone-min-sites": 25,
    "fallback-max-refine-iter": -1,
}


def _method(value):
    if value in _RETIRED:
        raise TwigError(
            f"Retired enrichment method {value!r}. To reproduce a historical run, "
            "use its original Twig revision. For new runs choose macse, guarded "
            "or independent-local explicitly."
        )
    if value not in ENRICHMENT_METHODS:
        raise TwigError(f"Unknown enrichment method: {value!r}")
    return value


def _cli_method(value):
    try:
        return _method(value)
    except TwigError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def _validate_trim(pre, *, parents=None):
    blocks = pre["trim-method"] == "homolog-blocks"
    if not blocks and pre.get("fragment-policy") in {"reviewed", "reviewed-short"}:
        raise TwigError("Reviewed fragment policy requires homolog-blocks")
    if blocks and pre.get("skip-macse-trim"):
        raise TwigError("--skip-macse-trim conflicts with --trim-method homolog-blocks")
    if pre.get("reuse-identical-cds") and (
        blocks or pre.get("skip-macse-trim") or parents is False
    ):
        raise TwigError(
            "--reuse-identical-cds requires MACSE trimming and --isoform-parent-map"
        )


def _validate_cds(cds, *, evidence, manual=False):
    """Apply the same cross-option rules before scheduling and on direct invocation."""
    engine = cds.get("engine", "macse")
    hybrid = engine == "hybrid"
    strategy = cds.get("backbone-strategy", "auto")
    if strategy not in ("auto", "fast") or (
        strategy == "fast" and (engine not in {"hybrid", "mafft-protein"} or manual)
    ):
        raise TwigError(
            "Use --backbone-strategy fast with hybrid or mafft-protein and no supplied backbone"
        )
    method = _method(cds.get("enrichment-method", "macse"))
    policy = cds.get("insertion-policy", "all")
    if policy not in ("all", "shared", "checked") or (
        policy != "all" and method != "independent-local"
    ):
        raise TwigError(
            "Use --insertion-policy shared or checked with --enrichment-method independent-local"
        )
    if method != "macse" and not hybrid:
        raise TwigError("Enrichment requires --engine hybrid")
    if cds.get("audit-frames") and (not hybrid or not evidence):
        raise TwigError(
            "--audit-frames requires hybrid and homolog-blocks --pre-evidence"
        )
    limit = cds.get("traceback-mb", 0)
    if limit < 0 or (limit and method not in LOCAL_METHODS):
        raise TwigError(
            "Use nonnegative --traceback-mb with guarded or independent-local"
        )
    heap = cds.get("enrichment-heap-gb", 0)
    if heap < 0 or (heap and not hybrid and not manual):
        raise TwigError(
            "Use --enrichment-heap-gb with hybrid or manual backbone enrichment"
        )
    workers = cds.get("enrichment-workers", 1)
    if workers < 1 or (workers > 1 and not hybrid and not manual):
        raise TwigError(
            "Use a positive --enrichment-workers with hybrid or manual backbone enrichment"
        )
    if cds.get("max-refine-iter", -1) != -1 and (engine != "macse" or manual):
        raise TwigError(
            "--max-refine-iter applies only to joint MACSE. For hybrid use --fallback-max-refine-iter"
        )
    if not hybrid and (
        cds.get("fallback-on-enrichment-error")
        or any(cds.get(k, v) != v for k, v in _HYBRID_DEFAULTS.items())
    ):
        raise TwigError(
            "Backbone thresholds and fallback settings require --engine hybrid"
        )
    if (
        cds.get("backbone-min-samples", 3) < 2
        or cds.get("backbone-min-sites", 25) < 1
        or cds.get("fallback-max-refine-iter", -1) < -1
        or cds.get("max-refine-iter", -1) < -1
    ):
        raise TwigError("Invalid backbone thresholds or refinement limit")
