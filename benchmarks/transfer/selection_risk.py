"""Cross-validate pre-test risk and detection scores by simulated history."""

import argparse
from pathlib import Path

import numpy as np

from .score import _read
from .simulate import _tsv


def _features(r, stage, unstable=None):
    """Use only alignment observables and planned contrasts, excluding fit outputs."""
    design = [int(r["samples"] == s) for s in ("16", "32", "64")] + [
        int(r["foreground"] == s) for s in ("clade", "multiple")
    ]
    width = int(r["codons"])
    features = design + [
        np.log(width),
        float(r["shared_codons"]) / width,
        float(r["replicated_codons"]) / width,
        float(r["informative_nt"]) / (3 * width),
    ]
    for field in ("test", "reference"):
        features.extend(
            [
                float(r[field + "_callable"]) / (width * int(r[field + "_tips"])),
                float(r[field + "_synonymous_columns"]) / width,
            ]
        )
    risk = features + [float(stage["near"]), int(stage["chosen"] == "skip-trimal")]
    models = dict(design=design, information=features, context=risk)
    if unstable is not None:
        models["stability"] = risk + [unstable]
    return models


def _predict(x, y, folds):
    """Fit ridge logistic regression with training-only centering and scaling."""
    out = np.zeros(len(y))
    for f in np.unique(folds):
        train = folds != f
        scale = x[train].std(axis=0)
        z = (x - x[train].mean(axis=0)) / np.where(scale > 1e-8, scale, 1)
        z = np.column_stack([np.ones(len(z)), z])
        a = z[train]
        beta = np.zeros(a.shape[1])
        penalty = np.diag([0] + [5] * (len(beta) - 1))
        for _ in range(60):
            p = 1 / (1 + np.exp(-np.clip(a @ beta, -30, 30)))
            h = (a.T * (p * (1 - p))) @ a + penalty
            step = np.linalg.solve(h, a.T @ (y[train] - p) - penalty @ beta)
            beta += step
            if np.max(abs(step)) < 1e-7:
                break
        else:
            raise ValueError("Risk fit did not converge")
        out[~train] = 1 / (1 + np.exp(-np.clip(z[~train] @ beta, -30, 30)))
    return out


def _auc(y, prob):
    if len(set(y)) != 2:
        return None
    diff = prob[y == 1, None] - prob[y == 0]
    return float(np.mean((diff > 0) + 0.5 * (diff == 0)))


def _evaluate(final, audit, panels=None):
    stages = {(r["group"], r["samples"]): r for r in _read(audit / "stages.tsv")}
    cases = [
        r
        for r in _read(final / "calls.tsv")
        if r["arm"] == "phylogeny" and r["method"] == "busted"
    ]
    outputs = []
    summary = []
    for regime in ("null", "positive"):
        rows = [r for r in cases if r["regime"] == regime]
        features = []
        # Histories stay intact, including every assembly subset. Each block
        # of four includes two nulls and one family from each alternative.
        folds = np.array([int(r["group"][1:]) // 4 % 5 for r in rows])
        y = np.array([int(r["call"]) for r in rows])
        for r in rows:
            key = (r["group"], r["samples"])
            unstable = None
            if panels is not None:
                (stable,) = [
                    a
                    for a in _read(panels / key[0] / key[1] / "assessed.tsv")
                    if a["arm"] == "stable"
                ]
                if stable["baseline"] != r["sha"]:
                    raise ValueError(key)
                unstable = 1 - int(stable["codons"]) / int(r["codons"])
            features.append(_features(r, stages[key], unstable))
        preds = {}
        for name in features[0]:
            x = np.array([d[name] for d in features])
            pred = _predict(x, y, folds)
            preds[name] = pred
            for size in ["all", "8", "16", "32", "64"]:
                mask = np.array([size in ("all", r["samples"]) for r in rows])
                summary.append(
                    dict(
                        regime=regime,
                        model=name,
                        samples=size,
                        n=int(mask.sum()),
                        auc=_auc(y[mask], pred[mask]),
                        brier=float(np.mean((pred[mask] - y[mask]) ** 2)),
                    )
                )
        for j, r in enumerate(rows):
            outputs.append(
                dict(
                    group=r["group"],
                    samples=r["samples"],
                    regime=regime,
                    fold=folds[j],
                    call=y[j],
                    **{k: v[j] for k, v in preds.items()},
                )
            )
    _tsv(audit / "predictions.tsv", outputs)
    _tsv(audit / "prediction-summary.tsv", summary)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("final", type=Path)
    p.add_argument("audit", type=Path)
    p.add_argument("--panels", type=Path)
    _evaluate(**vars(p.parse_args()))
