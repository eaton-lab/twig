"""Validate a paired BUSTED model trial using archived, hash-pinned alignments."""

import argparse
import json
import math
import shlex
from collections import defaultdict
from pathlib import Path
from statistics import mean

import numpy as np

from .placement import _fasta
from .score import _read
from .selection_calls import _validate
from .simulate import _digest, _tsv

MODELS = {
    "baseline": (False, False),
    "srv": (True, False),
    "error": (False, True),
    "both": (True, True),
}
ARMS = ("oracle", "local", "realign_mask")


def _model(report, model, sites, tree):
    """Audit fitted parameters, not just the requested command-line switches."""
    stats = _validate(report, "busted", sites, tree)
    srv, sink = MODELS[model]
    settings = report["analysis"]["settings"]
    expected = {
        "srv": "Yes" if srv else "No",
        "error-sink": int(sink),
        "multiple-hit": "None",
        "mss": "No",
    }
    if any(settings.get(k) != v for k, v in expected.items()):
        raise ValueError(f"Unexpected {model} model {settings}")
    fit = report["fits"]["Unconstrained model"]
    rates = fit["Rate Distributions"]
    if len(rates.get("Synonymous site-to-site rates", {})) != 3 * srv:
        raise ValueError("Wrong number of synonymous classes")
    for name in ("Test", "Background"):
        classes = rates[name]
        if len(classes) != 2 + sink or not math.isclose(
            sum(r["proportion"] for r in classes.values()), 1, abs_tol=1e-6
        ):
            raise ValueError("Expected two biological classes and optional error class")
        if sink:
            error = classes["0"]
            if not (
                error["omega"] >= 99.99999 and 0 <= error["proportion"] <= 0.0100001
            ):
                raise ValueError(f"Invalid error class {error}")
    # HyPhy 2.5.93 uses a half chi-square(2) tail. Tiny negative LRTs
    # occur at the boundary. Preserve them in the ledger for diagnostics.
    lrt = stats["lrt"]
    if not math.isfinite(lrt) or not math.isclose(
        stats["p"], 0.5 * math.exp(-max(lrt, 0) / 2), abs_tol=1e-7
    ):
        raise ValueError(f"Inconsistent p and LRT {stats}")
    null = report["fits"].get("Constrained model")
    delta = 2 * (fit["Log Likelihood"] - null["Log Likelihood"]) if null else 0
    if not math.isfinite(delta) or (not null and lrt != 0):
        raise ValueError("Inconsistent null likelihood")
    # On refitting the alternative, HyPhy can stop at omega=1 or zero
    # biological mass. The JSON may still contain the earlier null fit.
    # The test in this case is explicitly zero, not a subtraction of stale fits.
    last = rates["Test"][str(1 + int(sink))]
    boundary = lrt == 0 and (last["omega"] <= 1 or last["proportion"] == 0)
    return dict(
        p=stats["p"],
        lrt=lrt,
        call=stats["call"],
        lrt_delta=delta - lrt,
        boundary=int(boundary),
        numerical_warning=int(
            (not boundary and abs(delta - lrt) > 0.01) or lrt < -0.01
        ),
        error_mass=rates["Test"]["0"]["proportion"] if sink else 0,
    )


def _check(root, r, model, tree, sites):
    """Require the fit receipt and the intended analysis before scoring a family."""
    tag = r["tag"]
    archived = model == "baseline" and "baseline_result" in r
    if archived:
        path = root.parent / r["baseline_result"]
        checksum = r["baseline_sha256"]
    else:
        folder = root / "fits" / f"{tag}-{model}"
        path = folder / "result.json"
        checksum = (folder / "done").read_text().split()[0]
        cmd = shlex.split((folder / "command").read_text())
        srv, sink = MODELS[model]
        # Workers use different absolute roots. Check the matrix and its
        # sibling tree together so an unrelated same-size fit cannot pass.
        if len(cmd) < 6 or cmd[1] != "CPU=1" or cmd[3:5] != ["busted", "--alignment"]:
            raise ValueError(f"Unexpected analysis in {folder}")
        matrix = Path(cmd[5])
        if matrix.name != tag + ".fa" or matrix.parent.name != "inputs":
            raise ValueError(f"Unexpected alignment in {folder}")
        expected = {
            "--alignment": str(matrix),
            "--tree": str(matrix.with_name("tree.nwk")),
            "--branches": "Test",
            "--rates": "2",
            "--grid-size": "25",
            "--kill-zero-lengths": "No",
            "--srv": "Yes" if srv else "No",
            "--error-sink": "Yes" if sink else "No",
            "--output": "result.json",
        }
        if (
            len(cmd[4:]) != 2 * len(expected)
            or dict(zip(cmd[4::2], cmd[5::2])) != expected
        ):
            raise ValueError(f"Unexpected model arguments in {folder}")
    if _digest(path) != checksum:
        raise ValueError(f"Fit changed {path}")
    report = json.loads(path.read_bytes())
    if not archived and Path(report["input"]["file name"]) != matrix:
        raise ValueError(f"Wrong matrix {path}")
    stats = _model(report, model, sites, tree)
    # Use the same internal timer for archived and new fits. Never count
    # Slurm queue time or add two copies of a reused matrix to runtime.
    seconds = report["timers"]["Overall"]["timer"]
    if not math.isfinite(seconds) or seconds < 0:
        raise ValueError(f"Invalid HyPhy timer {path}")
    return dict(
        model=model, tag=tag, result_sha256=checksum, hyphy_seconds=seconds, **stats
    )


def _ledger(root, smoke, partial=False):
    treefile = root / "inputs/tree.nwk"
    tree = (
        treefile.read_text()
        .strip()
        .rstrip(";")
        .replace("{Test}", "")
        .replace("{Reference}", "")
    )
    ledger = []
    for r in _read(root / "assignments.tsv"):
        if smoke and r["stage"] != "smoke":
            continue
        f = root / "inputs" / (r["tag"] + ".fa")
        if _digest(f) != r["matrix_sha256"] or _digest(treefile) != r["tree_sha256"]:
            raise ValueError(f"Input mismatch {f}")
        seqs = _fasta(f)
        lengths = {len(x) for x in seqs.values()}
        if len(seqs) != 10 or len(lengths) != 1 or next(iter(lengths)) % 3:
            raise ValueError(f"Invalid matrix {f}")
        for model in MODELS:
            if (
                partial
                and model != "baseline"
                and not (root / "fits" / (r["tag"] + "-" + model) / "done").exists()
            ):
                continue
            ledger.append(_check(root, r, model, tree, next(iter(lengths)) // 3))
    keys = {(r["model"], r["tag"]) for r in ledger}
    if len(keys) != len(ledger) or (
        not partial and len(keys) != (96 if smoke else 4600)
    ):
        raise ValueError("Missing or duplicate fits")
    return ledger


def _panel(root, ledger):
    """Re-expand two byte-identical treatment pairs only after validating all fits."""
    info = _read(root / "assignments.tsv")
    batches = {r["batch"] for r in info}
    if len(batches) != 2:
        raise ValueError("Expected two independent development panels")
    refs = {
        (batch, r["group"], r["arm"]): r
        for batch in batches
        for r in _read(root.parent / batch / "busted.tsv")
        if r["arm"] in ARMS
    }
    index = {(r["model"], r["tag"]): r for r in ledger}
    records = {}
    for r in info:
        for arm in r["arms"].split(","):
            key = (r["batch"], r["group"], arm)
            ref = refs[key]
            if (
                ref["sha"] != r["matrix_sha256"]
                or ref["result_sha256"] != r["baseline_sha256"]
            ):
                raise ValueError(f"Unmatched archived results for {key}")
            for model in MODELS:
                fit = index[model, r["tag"]]
                name = (*key, model)
                if name in records:
                    raise ValueError(f"Duplicate grid entry {name}")
                records[name] = dict(
                    batch=r["batch"],
                    group=r["group"],
                    arm=arm,
                    **{
                        k: ref[k]
                        for k in [
                            "panel",
                            "regime",
                            "challenge",
                            "origin",
                            "fragmented",
                            "possible",
                            "precision",
                            "recall",
                            "f1",
                        ]
                    },
                    **fit,
                )
    if len(records) != 4608 or len(refs) != 1152:
        raise ValueError("Incomplete paired grid")
    return records


def _rank(rows):
    """Compute within-challenge concordance with half weight for ties."""
    grouped = defaultdict(list)
    for r in rows:
        if r["panel"] == "weak":
            grouped[r["batch"], r["challenge"]].append(r)
    cells = []
    for case in grouped.values():
        pos = [r["lrt"] for r in case if r["regime"] == "positive"]
        neg = [r["lrt"] for r in case if r["regime"] != "positive"]
        if len(neg) != 12 or len(pos) != 12:
            raise ValueError("Unbalanced weak challenge")
        cells.append(mean((a > b) + 0.5 * (a == b) for a in pos for b in neg))
    return mean(cells)


def _crossfit(rows):
    """Calibrate to the 5% target on the opposite seed, recording realized specificity."""
    batches = sorted({r["batch"] for r in rows})
    if len(batches) != 2:
        raise ValueError("Two batches required for a cross-panel comparison")
    for target in batches:
        train = [
            r["lrt"] for r in rows if r["batch"] != target and r["regime"] != "positive"
        ]
        if len(train) != 96:
            raise ValueError("Expected 96 independent training negatives")
        # The fifth-highest value gives at most 4 calls among 96 training
        # negatives. Do not force equal numbers of calls on held-out data.
        threshold = sorted(train, reverse=True)[4]
        for r in rows:
            if r["batch"] == target:
                r["heldout_cutoff"] = threshold
                r["heldout_call"] = int(r["lrt"] > threshold)


def _paired(diff, rng):
    """Resample whole family differences, retaining their paired outcomes."""
    vals = np.asarray(diff, dtype=float)
    samples = rng.choice(vals, size=(4000, len(vals)))
    low, high = np.quantile(samples.mean(axis=1), [0.025, 0.975])
    return dict(delta=vals.mean(), lo=low, hi=high)


def _compare(root, ledger):
    panel = _panel(root, ledger)
    summary = []
    per_seed = []
    transitions = []
    flags = []
    rng = np.random.default_rng(991042)
    for arm in ARMS:
        for model in MODELS:
            rows = [
                r for r in panel.values() if r["model"] == model and r["arm"] == arm
            ]
            _crossfit(rows)
            bins = defaultdict(list)
            for r in rows:
                case = (r["batch"], r["group"])
                previous = panel[case + (arm, "baseline")]
                true = panel[case + ("oracle", model)]
                benchmark = panel[case + ("oracle", "baseline")]
                label = (
                    r["panel"]
                    if r["regime"] == "positive"
                    else "relaxed"
                    if r["regime"] == "relaxed"
                    else "strict"
                )
                r.update(
                    category=label,
                    matched_truth=true["call"],
                    stock_truth=benchmark["call"],
                    same_arm_baseline=previous["call"],
                )
                bins[label].append(r)
                if r["numerical_warning"]:
                    flags.append(r)
            bins["negative"] = bins["strict"] + bins["relaxed"]
            for label, subset in bins.items():
                for ref in ("same_arm_baseline", "matched_truth", "stock_truth"):
                    delta = [r["call"] - r[ref] for r in subset]
                    transitions.append(
                        dict(
                            arm=arm,
                            model=model,
                            category=label,
                            against=ref,
                            n=len(delta),
                            lost=delta.count(-1),
                            gained=delta.count(1),
                            both=sum(r["call"] * r[ref] for r in subset),
                            **_paired(delta, rng),
                        )
                    )
            for b in sorted({r["batch"] for r in rows}):
                per_seed.append(
                    dict(
                        batch=b,
                        arm=arm,
                        model=model,
                        **{
                            k: sum(r["call"] for r in v if r["batch"] == b)
                            for k, v in bins.items()
                        },
                        cv_threshold=next(
                            r["heldout_cutoff"] for r in rows if r["batch"] == b
                        ),
                        cv_false=sum(
                            r["heldout_call"]
                            for r in bins["negative"]
                            if r["batch"] == b
                        ),
                        cv_weak=sum(
                            r["heldout_call"] for r in bins["weak"] if r["batch"] == b
                        ),
                    )
                )
            counts = {
                key: sum(r["call"] for r in subset) for key, subset in bins.items()
            }
            shared = sum(r["call"] * r["stock_truth"] for r in bins["weak"])
            summary.append(
                dict(
                    arm=arm,
                    model=model,
                    **counts,
                    stock_weak_shared=shared,
                    own_weak_shared=sum(
                        r["call"] * r["matched_truth"] for r in bins["weak"]
                    ),
                    own_weak_total=sum(r["matched_truth"] for r in bins["weak"]),
                    weak_auc=_rank(rows),
                    cv_negative=sum(r["heldout_call"] for r in bins["negative"]),
                    cv_weak=sum(r["heldout_call"] for r in bins["weak"]),
                    precision=mean(float(r["precision"]) for r in rows),
                    recall=mean(float(r["recall"]) for r in rows),
                    f1=mean(float(r["f1"]) for r in rows),
                    warnings=sum(r["numerical_warning"] for r in rows),
                    screening_target=int(counts["negative"] <= 25 and shared >= 23)
                    if arm == "realign_mask"
                    else "",
                )
            )
    _tsv(root / "family-models.tsv", list(panel.values()))
    _tsv(root / "summary.tsv", summary)
    _tsv(root / "by-seed.tsv", per_seed)
    _tsv(root / "transitions.tsv", transitions)
    if flags:
        _tsv(root / "numerical.tsv", flags)


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--smoke", action="store_true")
    mode.add_argument(
        "--progress",
        action="store_true",
        help="Audit finished fits without producing incomplete estimates.",
    )
    args = parser.parse_args()
    rows = _ledger(args.root, args.smoke, args.progress)
    if args.progress:
        for model in MODELS:
            data = [r for r in rows if r["model"] == model]
            print(
                model,
                len(data),
                "verified,",
                sum(r["numerical_warning"] for r in data),
                "numerical flags",
            )
        return
    _tsv(args.root / ("smoke.verified" if args.smoke else "ledger.tsv"), rows)
    if not args.smoke:
        _compare(args.root, rows)
    print(
        len(rows),
        "validated fits including baseline",
        sum(r["numerical_warning"] for r in rows),
        "numerical flags",
    )


if __name__ == "__main__":
    _main()
