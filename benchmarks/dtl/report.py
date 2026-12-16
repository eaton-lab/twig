"""Score recipient and descendant identity separately from rate recovery."""

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean

from .evaluate import _rates
from .simulate import BASE, CHILDREN, SHIFT, SHIFTED, SIZES, TREE


def _write(path, rows):
    with path.open("w") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def _truth(row):
    # Extinct transfers leave no extant sequence. Do not condition scoring
    # on the donor surviving or the event being evident from a sister pair.
    truth = {}
    for k, donor, recipient, left, right in row["events"]:
        if k != "T" or not right:
            continue
        key = (row["family"], recipient, ",".join(right))
        if key in truth:
            raise ValueError("Two indistinguishable transfer histories")
        desc = set(TREE.get_nodes(recipient)[0].get_leaf_names())
        extent = {row["links"][i] for i in right} & desc
        status = "terminal" if not CHILDREN[recipient] else "ancestral"
        truth[key] = (donor, status, len(extent), bool(left))
    return truth


def _metrics(group, truth, called, negative):
    tp = len(called & truth)
    fp = len(called - truth)
    correct = {(g, ids) for g, d, ids in called}
    return dict(
        hits=tp,
        wrong=fp,
        missed=len(truth) - tp,
        precision=round(100 * tp / len(called), 2) if called else None,
        recall=round(100 * tp / len(truth), 2) if truth else None,
        exact_copy=sum((g, ids) in correct for g, d, ids in truth),
        wrong_branch=sum((g, ids) in correct for g, d, ids in truth - called),
        negative=len(negative),
        false_families=len({g for g, _, _ in called} & negative),
        same_calls=len(called & group),
        changed=len(group ^ called),
    )


def _summary(root, partial=False):
    rates = []
    estimates = {}
    for design in "HUL":
        for n in SIZES:
            for m in "GC":
                for r in (1, 2, 3):
                    key = f"{design}{r}-{n}-{m}"
                    fit = root / "fit" / key
                    if partial and not fit.exists():
                        continue
                    values = _rates(fit)
                    if set(values) != set(CHILDREN):
                        raise ValueError("Missing rates")
                    for branch, v in values.items():
                        if (
                            v
                            != values["R1" if branch in SHIFTED and m == "C" else "D1"]
                            or v[2] != values["R1"][2]
                        ):
                            raise ValueError("Clade assignment error")
                    estimates[key] = values
                    # A pooled fit on heterogeneous truth has no single true
                    # duplication or loss rate. Score only its shared T there.
                    pars = list(values["D1"]) + list(values["R1"][:2])
                    truth = list(BASE) + list((SHIFT if design != "U" else BASE)[:2])
                    if design == "L":
                        truth[2] = 0.0015
                    err = [abs(v / t - 1) * 100 for v, t in zip(pars, truth)]
                    rates.append(
                        dict(
                            fit=key,
                            design=design,
                            n=n,
                            model=m,
                            rep=r,
                            D=pars[0],
                            L=pars[1],
                            T=pars[2],
                            D_R=pars[3],
                            L_R=pars[4],
                            T_error_pct=round(err[2], 3),
                            max_error_pct=round(max(err), 3)
                            if design == "U" or m == "C"
                            else None,
                        )
                    )
    _write(root / "rates.tsv", rates)
    results = []
    examples = []
    stability = []
    calls_by_key = {}
    for design in ["H", "U", "L", "Z"]:
        data = [
            json.loads(x) for x in (root / f"{design}0.jsonl").read_text().splitlines()
        ]
        groups = defaultdict(list)
        for row in data:
            groups[row.get("control", design)].append(row)
        files = sorted((root / "scores").glob(f"{design}0-*.json"))
        for subset, rows in groups.items():
            panel = {x["family"] for x in rows}
            truth = {k: v for row in rows for k, v in _truth(row).items()}
            negative = panel - {g for g, _, _ in truth}
            exact = set(truth)
            store = {}
            ll = {}
            for f in files:
                run = json.loads(f.read_text())
                label = run["label"]
                if (
                    set(run["calls"]) != {x["family"] for x in data}
                    or run["draws"] != 100
                    or set(run["rates"]) != set(CHILDREN)
                    or set(x["family"] for x in run["likelihoods"]) != set(run["calls"])
                    or label in store
                    or label[0] != ("H" if design == "Z" else design)
                    or ("oracle" not in label and label not in estimates)
                ):
                    raise ValueError("Inconsistent test set")
                for s, v in run["rates"].items():
                    want = (
                        estimates[label][s]
                        if label in estimates
                        else SHIFT
                        if label.startswith(("H-oracle", "L-oracle")) and s in SHIFTED
                        else BASE
                    )
                    if design == "L" and "oracle" in label:
                        want = (*want[:2], 0.0015)
                    if tuple(v) != want:
                        raise ValueError("Contaminated fit")
                store[label] = {
                    (g, d, ids): support
                    for g in panel
                    for d, ids, support in run["calls"][g]
                }
                ll[label] = sum(
                    float(x["ll"]) for x in run["likelihoods"] if x["family"] in panel
                )
            if not store:
                continue
            oracle = ("H" if design == "Z" else design) + "-oracle"
            for cutoff in [50, 80, 95]:
                ref = {k for k, support in store[oracle].items() if support >= cutoff}
                if f"{oracle[0]}1-5000-G" in store and f"{oracle[0]}1-5000-C" in store:
                    # Paired fitted-model screen, using identical trees and seeded
                    # draws. Agreement cannot establish independent corroboration.
                    ga, ca = (
                        {
                            k
                            for k, sup in store[f"{oracle[0]}1-5000-{m}"].items()
                            if sup >= cutoff
                        }
                        for m in "GC"
                    )
                    for mode, chosen in [
                        ("both", ga & ca),
                        ("either", ga | ca),
                        ("only_G", ga - ca),
                        ("only_C", ca - ga),
                    ]:
                        stability.append(
                            dict(
                                panel=subset,
                                threshold=cutoff,
                                model=mode,
                                **_metrics(ref, exact, chosen, negative),
                            )
                        )
                for label, supports in store.items():
                    called = {k for k, support in supports.items() if support >= cutoff}
                    metrics = _metrics(ref, exact, called, negative)
                    results.append(
                        dict(
                            panel=subset,
                            fit=label,
                            threshold=cutoff,
                            families=len(panel),
                            truth=len(truth),
                            **metrics,
                            ll=round(ll[label], 3),
                        )
                    )
                    if cutoff == 80:
                        calls_by_key[subset, label] = called
            # Export an auditable list of the exact events, including missed events
            # and high-scoring decoys. Reference the complete draw counts on disk.
            for k in sorted(
                exact.union(*(calls_by_key[subset, label] for label in store))
            ):
                g, d, ids = k
                donor, kind, extent, alive = truth.get(k, ("", "", "", ""))
                row = dict(
                    panel=subset,
                    family=g,
                    recipient=d,
                    copies=ids,
                    simulated=int(k in truth),
                    donor=donor,
                    age=kind,
                    occupied_descendant_taxa=extent,
                    donor_survived=alive,
                    true_rate_votes=store[oracle].get(k, 0),
                    repeat_votes=store[oracle + "-repeat"].get(k, 0)
                    if oracle + "-repeat" in store
                    else None,
                )
                for m in "GC":
                    for n in SIZES:
                        labels = [
                            run_id for run_id in store if run_id.endswith(f"-{n}-{m}")
                        ]
                        row[f"{m}_{n}"] = ",".join(
                            str(store[run_id].get(k, 0)) for run_id in sorted(labels)
                        )
                examples.append(row)
    if stability:
        _write(root / "stability.tsv", stability)
    _write(root / "heldout.tsv", results)
    _write(root / "candidates.tsv", examples)
    summary = []
    for row in rates:
        if row["rep"] != 1:
            continue
        p, n, m = row["design"], row["n"], row["model"]
        batch = [x for x in rates if (x["design"], x["n"], x["model"]) == (p, n, m)]
        scored = [
            x
            for x in results
            if x["panel"] == p
            and x["threshold"] == 80
            and x["fit"] in {b["fit"] for b in batch}
        ]
        if len(scored) != 3:
            continue

        def avg(key):
            return round(mean(s[key] for s in scored), 2)

        summary.append(
            dict(
                panel=p,
                n=n,
                model=m,
                worst_T=max(x["T_error_pct"] for x in batch),
                worst_all=max(x["max_error_pct"] for x in batch)
                if row["max_error_pct"] is not None
                else None,
                mean_hits=avg("hits"),
                mean_wrong=avg("wrong"),
                precision=avg("precision"),
                recall=avg("recall"),
                mean_changed=avg("changed"),
                mean_ll=avg("ll"),
            )
        )
    if summary:
        _write(root / "summary.tsv", summary)
    if not partial and (len(summary) != 36 or len(results) != 3 * (114 + 5 * 3)):
        raise ValueError("Incomplete design")


if __name__ == "__main__":
    _summary(Path(sys.argv[1]), "--partial" in sys.argv)
