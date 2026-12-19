"""Render a self-contained view of the simulated ML experiment."""

import sys
from html import escape
from pathlib import Path
from statistics import mean

from .score import _read


def _table(headers, rows):
    head = "".join(f"<th>{escape(h)}</th>" for h in headers)
    body = "".join(
        "<tr>" + "".join(f"<td>{escape(str(x))}</td>" for x in row) + "</tr>"
        for row in rows
    )
    return (
        f"<div><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>"
    )


def _render(root):
    summary = _read(root / "summary.tsv")
    cols = {(r["group"], r["arm"]): r for r in _read(root / "alignments.tsv")}
    trees = {(r["group"], r["arm"]): r for r in _read(root / "trees-comparison.tsv")}
    ranks = {r["group"]: r for r in _read(root / "ranks.tsv")}
    severe = [g for g in ranks if (g, "edge") in trees]
    pairs = []
    for g in severe:
        actual = trees.get((g, "extra"), trees[g, "edge"])

        def score(r):
            return 100 * float(r["recall"])

        x, y = score(trees[g, "post"]), score(actual)
        pairs.append((y - x, g, x, y))
    pairs.sort(reverse=True)
    svg = (
        '<svg viewBox="0 0 720 '
        + str(42 + 23 * len(pairs))
        + '" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Paired internal split recovery by group">'
    )
    for tick in range(0, 101, 20):
        x = 86 + 5.25 * tick
        svg += f'<path d="M{x} 30v{23*len(pairs)}" stroke="#dae3e3"/><text x="{x}" y="20" text-anchor="middle">{tick}%</text>'
    for i, (delta, g, x, y) in enumerate(pairs):
        a, b = 86 + 5.25 * x, 86 + 5.25 * y
        row = 43 + i * 23
        svg += f'<g transform="translate(0 {row})"><title>{g} · {x:.1f}% → {y:.1f}%</title><text y="5">{g}</text><path d="M{a} 0H{b}" stroke="#9bafbb" stroke-width="2"/><circle cx="{a}" r="5" fill="#be502a"/><circle cx="{b}" r="3.6" fill="#007d75"/><text x="705" text-anchor="end" y="5">{delta:+.1f} pp</text></g>'
    svg += "</svg>"
    outcome = []
    for panel in ("all", "severe", "other"):
        for r in summary:
            if r["panel"] != panel:
                continue
            arm = {
                "post": "Standard",
                "edge": "Edge only",
                "retry": "Targeted retry",
                "family_score": "Per-group score",
                "raw": "Before post",
                "oracle": "Known ancestry",
            }[r["arm"]]
            outcome.append(
                (
                    {"all": "All", "severe": "≥50% lost", "other": "Others"}[panel],
                    r["groups"],
                    arm,
                    r["mean_split_pct"],
                    r["exact"],
                    r["attachment"] + "/" + r["assessed"],
                )
            )
    mean_gain = mean(x[0] for x in pairs)
    n_better = sum(x[0] > 0 for x in pairs)
    selected = sum(ranks[g]["winner"] == "profile-02" for g in severe)
    heading = f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
    <title>Twig | Recovering simulated gene trees</title><style>
    body{{font:16px/1.55 system-ui;color:#173040;background:#f4f5f2;margin:0}}main{{max-width:900px;margin:auto;padding:4%}}
    h1,h2{{font-family:Georgia,serif;font-weight:500;line-height:1.1}}h1{{font-size:42px;margin:12px 0}}h2{{margin-top:32px}}
    p{{max-width:780px}}b,a,small{{color:#007d75}}small{{font-weight:700;letter-spacing:2px}}
    svg{{width:96%;font-size:13px;fill:#173040;padding:2%}}div{{border-radius:9px;background:white;overflow:auto;margin:14px 0;max-height:710px}}
    table{{border-collapse:collapse;width:100%;font-size:14px;text-align:right;font-variant-numeric:tabular-nums}}td,th{{padding:9px;border-bottom:1px solid #e0e8e6;white-space:nowrap}}th{{background:#e1ebea;position:sticky;top:0}}td:first-child,th:first-child{{text-align:left}}
    tr:hover{{background:#eef3ef}}summary{{cursor:pointer}}</style><main>
    <small>TWIG &nbsp; / &nbsp; SIMULATED GENE FAMILIES</small><h1>How much signal survives filtering?</h1>
    <p>225 groups from 198 simulated histories in 16 samples. For each group we know the ancestry of every codon and the true gene tree. The benchmark scores branches on the same tips in every comparison.</p>
    <h2>Families losing at least half their callable bases</h2>
    <p>Skipping internal trimAl filtering improved {n_better} of {len(pairs)} trees. The average change was {mean_gain:+.1f} percentage points in the fraction of true internal splits recovered. The current calibration score preferred this alternative for {selected} of these groups when evaluated individually.</p>
    <p><strong style="color:#be502a">● Standard</strong> &nbsp; <b>● Skip trimAl</b> &nbsp; Hover over a row for values. Three alternative trees were fitted with extra tips and then restricted to shared tips.</p>
    <div>{svg}</div>
    <h2>Which differences matter?</h2>
    <p>Each group contributes equally to split recovery. Exact counts require every split to match. The last column tests the local position of the acquired lineage on the unrooted gene tree. It cannot date an acquisition or establish that transfer occurred.</p>"""
    table = _table(
        ["Panel", "Groups", "Alignment", "Splits %", "Exact", "Attachment"], outcome
    )
    rows = []
    for _, g, _, _ in pairs:
        rows.append(
            [
                g,
                trees[g, "post"]["tips"],
                ranks[g]["extra"],
                *[
                    round(100 * float(cols[g, a][m]), 1)
                    for a in ["edge", "post"]
                    for m in ["precision", "recall"]
                ],
                trees[g, "post"]["correct"],
                trees[g, "edge"]["correct"],
                trees[g, "post"]["expected"],
            ]
        )
    detail = _table(
        [
            "Group",
            "Tips",
            "Extra",
            "Edge P",
            "Edge R",
            "Post P",
            "Post R",
            "Post splits",
            "Edge splits",
            "True splits",
        ],
        rows,
    )
    (root / "index.html").write_text(
        heading
        + table
        + """<p>Targeted retry takes the higher-scoring profile for groups losing ≥50% of callable bases. Per-group score compares both profiles everywhere. Each uses the actual skip-trimAl exports. Edge only uses matched copies before internal filtering. Known ancestry uses the simulated site map on those copies. The simulation includes duplicates, transfers, losses, fragments and misannotations. Each ML fit uses GTR+G4 with no bootstraps. These results are conditional on simulated data and the retained copy set.</p><h2>Codon placement and recovered splits</h2><p>P and R are codon-pair precision and recall in percent. Counts compare matched rosters. Extra counts copies restored in the full skip-trimAl run.</p>"""
        + detail
        + """<p><a href="summary.tsv">Paired summary with intervals</a> · <a href="trees-comparison.tsv">Trees</a> · <a href="alignments.tsv">Codon scores</a> · <a href="ranks.tsv">Calibration scores</a></p></main></html>"""
    )


if __name__ == "__main__":
    _render(Path(sys.argv[1]))
