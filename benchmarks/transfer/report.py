"""Build a portable, offline summary from the completed benchmark scores."""

import argparse
import json
from html import escape
from pathlib import Path

import numpy as np
import pandas as pd

from .simulate import _tsv

_STYLE = """
body{margin:3rem auto;max-width:1000px;font:16px/1.55 system-ui;color:#182a3c;padding:0 20px}
h1,h2{line-height:1.2} h2{margin-top:2em;color:#125e63}
table{border-collapse:collapse;width:100%;font-size:14px;font-variant-numeric:tabular-nums}
td,th{text-align:right;padding:7px;border-bottom:1px solid #cfdadf}
td:first-child,th:first-child{text-align:left} th{background:#143351;color:white}
tr:nth-child(even){background:#f1f6f7} section{overflow:auto}
small{color:#52677c} p{max-width:85ch} strong{color:#125e63}
@media print{tr,h2{break-inside:avoid}h2{break-after:avoid}table{font-size:10px}}
"""


def _paired(a, b):
    """Resample histories together, including all their derived groups."""
    if set(a.index) != set(b.index) or not a.family.sort_index().equals(
        b.family.sort_index()
    ):
        raise ValueError("Unpaired benchmark")
    delta = (b.f1 - a.f1).groupby(a.family).mean().to_numpy()
    rng = np.random.default_rng(348721)
    means = rng.choice(delta, (5000, len(delta))).mean(axis=1)
    lo, hi = np.quantile(means, [0.025, 0.975])
    return dict(
        histories=len(delta),
        better=int((delta > 0).sum()),
        worse=int((delta < 0).sum()),
        mean_pp=100 * delta.mean(),
        lower_pp=100 * lo,
        upper_pp=100 * hi,
    )


def _report(root):
    scores = root / "scores"

    def read(name):
        return pd.read_table(scores / (name + ".tsv"))

    meta = json.loads((root / "data/dataset.json").read_text())
    panel = read("panel")
    places = read("placements")
    child = (
        read("child-first").set_index("group").rename(columns={"seconds": "engine_s"})
    )
    splits = read("tree-accuracy")
    screen = read("tree-screen")
    grid = read("by-inflation")
    strata = read("strata")
    guided = set(panel.loc[panel.guide == 1, "group"])
    if not set(child.index) <= guided or not guided:
        raise ValueError("Missing subgroup proposals")
    content = [
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">',
        "<title>Twig | Simulated transfer benchmark</title><style>"
        + _STYLE
        + "</style><body>",
        f'<small>TWIG &nbsp; / &nbsp; SIMULATED DATA &nbsp; / &nbsp; SEED {meta["seed"]}</small>',
        "<h1>Preserving a transfer and recognizing it are separate tests</h1>",
        f'<p>16 synthetic samples · {meta["families"]} independent histories · {meta["proteins"]:,} proteins. Results below use the held-out half of each scenario and divergence level. All transfers were explicitly simulated.</p>',
    ]

    def table(head, rows):
        content.append(
            "<section><table><thead><tr>"
            + "".join(f"<th>{escape(s)}</th>" for s in head.split("|"))
            + "</tr></thead><tbody>"
        )
        for row in rows:
            content.append(
                "<tr>" + "".join(f"<td>{escape(str(s))}</td>" for s in row) + "</tr>"
            )
        content.append("</tbody></table></section>")

    if (scores / "repeat.tsv").exists():
        repeat = read("repeat")
        matching = int(((repeat.first_only == 0) & (repeat.second_only == 0)).sum())
        content.append(
            f'<p>Independent DIAMOND repeat · {matching}/{len(repeat)} blocks identical by scored hit and multiplicity. Original search contained {repeat["first"].sum():,} hits.</p>'
        )
    g = grid[(grid.fold == "test") & (grid.scenario == "all")]
    base = g[g.inflation == 1.2].iloc[0]
    content.append(
        "<h2>1 · Clustering before alignment</h2><p>Pair requires all surviving acquired copies and a sampled donor or proxy together in an eligible group. Context also requires the focal native copy and its close relative. Replacement histories lack a native copy. Intact counts histories with all primary copies in one group.</p>"
    )
    table(
        "Inflation|Pair|Context|Intact|Mixed histories",
        [
            (
                r.inflation,
                f"{r.pair}/{r.pair_n}",
                f"{r.quartet}/{r.quartet_n}",
                f"{r.intact}/{r.n}",
                r.mixed,
            )
            for r in g.itertuples()
        ],
    )
    content.append(
        f"<p>The similarity screen flagged an acquired copy in <strong>{base.screen_hit}/{base.transfer}</strong> positive histories and a copy in <strong>{base.false_alarm}/{base.n-base.transfer}</strong> negative histories. This screen uses the same queries across inflation values.</p>"
    )
    content.append(
        "<h2>2 · How often does a donor-like split appear?</h2><p>This diagnostic looks for one or two R tips grouped with D tips. Positive counts require a real acquired tip. Negative counts show any alarm. The first column uses the actual simulated tree. The second uses BioNJ on true codon positions. The third uses BioNJ after standard Twig alignment and filtering. None uses DTL reconciliation.</p>"
    )
    methods = ["genealogy", "oracle", "standard", "guided_workflow"]
    content.append(
        "<p>Guided uses proposed profiles for eligible groups and the standard alignment everywhere else. Surviving descendants count as one acquisition per history. A hit requires at least one acquired tip.</p>"
    )
    totals = []
    for key in methods:
        part = screen[screen.method == key]
        if len(part) != base.n or part.family.nunique() != base.n:
            raise ValueError(f"Incomplete {key} assessment")
        totals.append(
            (
                key,
                f"{part.retained.sum()}/{part.surviving.sum()}",
                f"{part.correct_tip.sum()}/{base.transfer}",
                f"{part.false_alarm.sum()}/{base.n-base.transfer}",
            )
        )
    table("Source|Acquired copies present|Gains with a hit|Controls with a hit", totals)
    rows = []
    for scenario, x in screen[screen.method.isin(methods)].groupby("scenario"):
        positive = x.transfer.iloc[0]
        key = "correct_tip" if positive else "false_alarm"
        cells = [x.loc[x.method == m, key] for m in methods]
        rows.append(
            (
                scenario,
                "Transfer" if positive else "Control",
                *(f"{v.sum()}/{len(v)}" for v in cells),
            )
        )
    table("History|Truth|True tree|True columns|Standard|Guided", rows)
    content.append(
        "<p>Ancient duplication and differential loss can reproduce this split exactly. A positive result cannot establish a transfer. The design deliberately overrepresents difficult cases.</p>"
    )
    content.append(
        f"<h2>3 · Codon placement in {len(guided)} paired groups</h2><p>Precision measures the fraction of reported pairs with the same ancestral site. Recall measures the fraction of known pairs recovered. F1 is their harmonic mean. Values are means across groups. Times sum successful engine calls under concurrent local load and exclude pre- and post-processing.</p>"
    )
    rows = []
    comparisons = []

    def add(label, frame, stage):
        rows.append(
            (
                label,
                stage,
                len(frame),
                *(f"{frame[k].mean():.2%}" for k in ("precision", "recall", "f1")),
                f"{frame.engine_s.sum():.0f}" if stage == "raw" else "—",
            )
        )

    for stage in ["raw", "post"]:
        stage_rows = places[places.stage == stage]
        pair = {}
        for arm, expected in [("standard", set(panel.group)), ("guided", guided)]:
            frame = stage_rows[stage_rows.arm == arm].set_index(
                "group", verify_integrity=True
            )
            if set(frame.index) != expected:
                raise ValueError(f"Incomplete {arm} {stage}")
            pair[arm] = frame.loc[sorted(guided)]
            add(arm, pair[arm], stage)
        comparisons.append(
            dict(
                method="guided",
                stage=stage,
                **_paired(pair["standard"], pair["guided"]),
            )
        )
        if stage == "raw":
            raw = pair["guided"][["family", "scenario", "regime", "pre_n"]].copy()
            for arm in pair:
                raw[arm] = pair[arm].f1
            raw["delta_pp"] = (raw.guided - raw.standard) * 100
            raw["speed_ratio"] = pair["standard"].engine_s / pair["guided"].engine_s
            raw.sort_values("delta_pp").to_csv(scores / "group-deltas.tsv", sep="\t")
            for arm in pair:
                add(arm, pair[arm].loc[child.index], "raw")
            add("child-first", child, "raw")
            comparisons.append(
                dict(
                    method="child-first",
                    stage=stage,
                    **_paired(pair["standard"].loc[child.index], child),
                )
            )
    table("Method|Stage|Groups|Precision|Recall|F1|Seconds", rows)
    content.append(
        "<p>All paired groups started from identical pretrimmed CDS. Below, groups are stratified by the simulated divergence regime. Timing ratios above one favor guided alignment.</p>"
    )
    table(
        "Divergence|Groups|Standard F1|Guided F1|Change (pp)|Median time ratio",
        [
            (
                name,
                len(x),
                f"{x.standard.mean():.2%}",
                f"{x.guided.mean():.2%}",
                f"{x.delta_pp.mean():+.2f}",
                f"{x.speed_ratio.median():.2f}×",
            )
            for name, x in raw.groupby("regime")
        ],
    )
    _tsv(scores / "paired-deltas.tsv", comparisons)
    content.append(
        f"<p>The smaller panel adds uncertain copies within each child before merging, for the first {len(child)} proposals with complete child coverage in lexicographic ID order. Its endpoint is the raw alignment. Post-filter recall includes dropped rows and codons. {int(places.unmapped.sum()):,} callable codons across all outputs lacked an unambiguous projection.</p>"
    )
    table(
        "Versus standard|Stage|Histories|Better|Worse|Δ F1 (pp)|95% interval",
        [
            (
                r["method"],
                r["stage"],
                r["histories"],
                r["better"],
                r["worse"],
                f'{r["mean_pp"]:+.2f}',
                f'{r["lower_pp"]:+.2f} to {r["upper_pp"]:+.2f}',
            )
            for r in comparisons
        ],
    )
    content.append(
        "<p>Paired bootstrap over simulated histories, 5,000 resamples. Intervals describe this panel only. Child-first is exploratory.</p>"
    )
    rows = []
    for label, subset, arms in [
        ("Paired", guided, ("standard", "guided")),
        ("Early addition", set(child.index), ("standard", "guided", "child-first")),
    ]:
        for method in arms:
            x = strata[(strata.arm == method) & strata.group.isin(subset)]
            vals = []
            for k in ("within", "between", "residual"):
                z = x[x.stratum == k]
                denom = z.proposed + z.possible
                values = (2 * z.correct / denom).dropna()
                vals.append(
                    f"{values.mean():.2%} ({len(values)})" if len(values) else "—"
                )
            rows.append((label, method, *vals))
    content.append(
        "<h2>4 · Which codon pairs are affected?</h2><p>Mean raw F1 with contributing group counts. Residual pairs have at least one member outside the proposed subgroups.</p>"
    )
    table("Panel|Method|Within subgroup|Across subgroups|Residual", rows)
    content.append(
        "<h2>5 · Tree accuracy</h2><p>Mean fraction of true unrooted splits recovered per group. Each oracle uses exactly the same tips and all observable homologous codons. Pairwise nucleotide distances use callable bases. The reference gene tree is pruned to those tips before scoring.</p>"
    )
    a = (
        splits[splits.group.isin(guided)]
        .pivot(index="group", columns="arm", values="recall")
        .dropna()
    )
    table(
        "Method|Groups|Observed|True columns",
        [
            (arm, len(a), f"{a[arm].mean():.2%}", f"{a[arm+'_oracle'].mean():.2%}")
            for arm in ("standard", "guided")
        ],
    )
    content.append(
        "<p>These simulated families do not measure the frequency of transfer in nature. Independent ancestral sequences, stylized duplication histories, and simplified annotation limit extrapolation. No biological gene or empirical tree supplied the answer key.</p></body></html>"
    )
    (root / "report.html").write_text("\n".join(content))


def _main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", type=Path)
    _report(p.parse_args().project)


if __name__ == "__main__":
    _main()
