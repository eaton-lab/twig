"""Validate paired HyPhy fits and report directional decisions and uncertainty."""

import argparse
import json
import math
from pathlib import Path
from statistics import median

from .placement import _fasta
from .score import _read
from .selection_results import ARMS, FOREGROUND
from .simulate import _digest, _tsv


def _wilson(yes, n):
    """Binomial intervals use independent families as the unit of replication."""
    z = 1.959963984540054
    mid = (yes + z * z / 2) / (n + z * z)
    span = z * math.sqrt(yes * (n - yes) / n + z * z / 4) / (n + z * z)
    return max(0.0, mid - span), min(1.0, mid + span)


def _validate(result, method, sites, tree, *, labels=None, tips=10):
    tested = result["tested"]["0"]
    foreground = {n.lower() for n, v in tested.items() if v.lower() == "test"}
    label = "reference" if method == "relax" else "background"
    reference = {n.lower() for n, v in tested.items() if v.lower() == label}
    expected = (
        FOREGROUND
        if labels is None
        else {n.lower() for n, v in labels.items() if v == "Test"}
    )
    background = (
        set("a1 a2 b1 b2 r1 r2 a12 b12 dup ref".split())
        if labels is None
        else {n.lower() for n, v in labels.items() if v == "Reference"}
    )
    if foreground != expected or reference != background or len(tested) != 2 * tips - 3:
        raise ValueError("Mismatched branch assignment")
    info = result["input"]
    if (
        result["runtime"] != "2.5.93"
        or info["number of sites"] != sites
        or info["number of sequences"] != tips
        or info["trees"]["0"] != tree
    ):
        raise ValueError(f"Unexpected analysis input {info}")
    stats = result["test results"]
    p = stats["p-value"]
    if not 0 <= p <= 1:
        raise ValueError("Invalid probability")
    k = None
    if method == "relax":
        k = stats["relaxation or intensification parameter"]
        if not math.isfinite(k) or k < 0:
            raise ValueError("Unexpected K")
    # The RELAX LRT detects shifts in either direction. A significant K>1
    # is intensification and must not be counted as power for relaxation.
    call = p < 0.05 and (k is None or k < 1)
    fit = "RELAX alternative" if method == "relax" else "Unconstrained model"
    rates = result["fits"][fit]["Rate Distributions"]["Test"]
    omega = sum(v["omega"] * v["proportion"] for v in rates.values())
    if not math.isfinite(omega) or omega < 0:
        raise ValueError("Invalid mean omega")
    return dict(
        p=p,
        k=k,
        lrt=stats["LRT"],
        significant=int(p < 0.05),
        call=int(call),
        mean_omega=omega,
    )


def _read_fit(root, remote, r, method, ledger):
    group = r["group"]
    arm = r["fit"]
    arms = json.loads((root / group / "arms.json").read_bytes())
    info = arms[arm]
    path = root / group / info["path"]
    if _digest(path) != info["sha"]:
        raise ValueError("Changed fit input")
    # A reused fit must match every labeled row. Comparing row order or
    # checking alignment width alone could silently pair the wrong matrices.
    if arm != r["arm"]:
        alt = arms[r["arm"]]
        other = root / group / alt["path"]
        if _digest(other) != alt["sha"] or _fasta(other) != _fasta(path):
            raise ValueError("Changed alignment for reused fit")
    local = root / group / "fits" / arm / method
    tag = f"{group}-{arm}"
    if (local / "fit.json").exists():
        record = json.loads((local / "fit.json").read_bytes())
        if (
            record["spec"]["tree"] != _digest(root / "tree.nwk")
            or record["spec"]["alignment"] != info["sha"]
        ):
            raise ValueError("Local input mismatch")
        receipt = record["sha"]
        result = local / "result.json"
        host = "local"
    else:
        # Keep interrupted batch receipts intact. Prefer a stock fit even
        # when the supplementary, reporting-only run also tested that input.
        batches = [remote, remote / "unstarted", *sorted(remote.glob("retry*"))]
        batch = next(
            (b for b in batches if (b / "results" / tag / method / "done").exists()),
            remote,
        )
        folder = batch / "results" / tag / method
        if (
            ledger[tag, method] != info["sha"]
            or _digest(root / "burg/inputs" / (tag + ".fa")) != info["sha"]
        ):
            raise ValueError("Remote input mismatch")
        receipt = (folder / "done").read_text().split()[0]
        result = folder / "result.json"
        host = "brain" if batch == remote else "brain/" + batch.name
    if _digest(result) != receipt:
        raise ValueError(f"Changed result {result}")
    return json.loads(result.read_bytes()), host, receipt


def _analyze(root, remote):
    profiles = json.loads((root / "panel.json").read_bytes())["profiles"]
    ledger = {}
    if remote:
        if _digest(root / "burg/tree.nwk") != _digest(root / "tree.nwk"):
            raise ValueError("Changed batch tree")
        for line in (root / "burg/tasks.tsv").read_text().splitlines():
            tag, method, sha = line.split()
            if (tag, method) in ledger:
                raise ValueError("Duplicate remote fit")
            ledger[tag, method] = sha
    tree = (
        (root / "tree.nwk")
        .read_text()
        .strip()
        .rstrip(";")
        .replace("{Reference}", "")
        .replace("{Test}", "")
    )
    calls = []
    for row in _read(root / "alignment-families.tsv"):
        for method in ("relax", "busted"):
            if method == "relax" and row["regime"] == "positive":
                continue
            data, host, sha = _read_fit(root, remote, row, method, ledger)
            try:
                result = _validate(data, method, int(row["codons"]), tree)
            except Exception as exc:
                raise ValueError(
                    f"Invalid fit {row['group']} {row['arm']} {method}"
                ) from exc
            # Compare estimates against generating parameters, separately
            # from sensitivity to changing the alignment of the same tips.
            k, low, high = profiles[
                "control" if row["regime"] == "null" else row["regime"]
            ]
            calls.append(
                dict(
                    group=row["group"],
                    regime=row["regime"],
                    arm=row["arm"],
                    fit=row["fit"],
                    f1=float(row["f1"]),
                    false_aa_pairs=int(row["false_aa_difference"]),
                    method=method,
                    host=host,
                    sha256=sha,
                    expected_k=k,
                    expected_omega=0.8 * low + 0.2 * high,
                    **result,
                )
            )
    return calls


def _report(root, remote):
    calls = _analyze(root, remote)
    _summarize(root, calls, ARMS, ("oracle", "adaptive", "paralog-insertions"))


def _summarize(root, calls, arms, bases):
    table = {(r["group"], r["arm"], r["method"]): r for r in calls}
    if len(table) != 112 * len(arms) or len(calls) != len(table):
        raise ValueError("Incomplete experiment")
    for r in calls:
        for base in bases:
            other = table[r["group"], base, r["method"]]
            r[base + "_change"] = r["call"] - other["call"]
            r[base + "_delta_p"] = r["p"] - other["p"]
    _tsv(root / "hyphy-families.tsv", calls)
    summary = []
    for method, regime in (
        ("relax", "null"),
        ("relax", "relaxed"),
        ("busted", "null"),
        ("busted", "relaxed"),
        ("busted", "positive"),
        ("busted", "nonpositive"),
    ):
        for arm in arms:
            rows = [
                r
                for r in calls
                if r["arm"] == arm
                and r["method"] == method
                and (
                    r["regime"] == regime
                    or (regime == "nonpositive" and r["regime"] != "positive")
                )
            ]
            n = len(rows)
            yes = sum(r["call"] for r in rows)
            lo, hi = _wilson(yes, n)
            out = dict(
                method=method,
                regime=regime,
                arm=arm,
                n=n,
                calls=yes,
                rate=yes / n,
                low=lo,
                high=hi,
                either_direction=sum(r["significant"] for r in rows),
                median_k=median(r["k"] for r in rows) if method == "relax" else None,
                median_omega=median(r["mean_omega"] for r in rows),
                median_abs_omega_error=median(
                    abs(r["mean_omega"] - r["expected_omega"]) for r in rows
                ),
                median_abs_k_error=(
                    median(abs(r["k"] - r["expected_k"]) for r in rows)
                    if method == "relax"
                    else None
                ),
            )
            for base in bases:
                pairs = [(r, table[r["group"], base, method]) for r in rows]
                out[base + "_gained"] = sum(a["call"] > b["call"] for a, b in pairs)
                out[base + "_lost"] = sum(a["call"] < b["call"] for a, b in pairs)
                out[base + "_delta_omega"] = median(
                    abs(a["mean_omega"] - b["mean_omega"]) for a, b in pairs
                )
            summary.append(out)
    _tsv(root / "hyphy-summary.tsv", summary)
    print(
        len(calls),
        "evaluations",
        len({(r["group"], r["fit"], r["method"]) for r in calls}),
        "distinct fits",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--remote", type=Path)
    args = p.parse_args()
    _report(args.root, args.remote)
