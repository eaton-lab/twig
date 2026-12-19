"""Offline ToyTree drawings for screened proteins and their optional validation trees."""

import math
import re
from html import escape
from xml.etree import ElementTree as ET

import toyplot.svg
import toytree

from twig.utils import TwigError
from twig.utils.legacy import DictReader


def _tips(folder):
    with (folder / "tips.tsv").open() as stream:
        rows = list(DictReader(stream, delimiter="\t"))
    tips = {r["tip"]: r for r in rows}
    if len(tips) != len(rows) or not all(tips):
        raise TwigError(f"Missing or duplicate tip IDs: {folder}/tips.tsv")
    return tips


def _svg(canvas):
    """Make ToyPlot's internal SVG IDs stable across independent exports."""
    svg = toyplot.svg.render(canvas)
    ids = {
        e.get("id"): f"tree-{i}"
        for i, e in enumerate(svg.iter())
        if re.fullmatch(r"t[0-9a-f]{32}", e.get("id", ""))
    }
    for e in svg.iter():
        if e.get("id") in ids:
            e.set("id", ids[e.get("id")])
        for attr, value in list(e.attrib.items()):
            if "#" in value:
                e.set(
                    attr,
                    re.sub(
                        r"#(t[0-9a-f]{32})\b",
                        lambda m: "#" + ids.get(m[1], m[1]),
                        value,
                    ),
                )
    return ET.tostring(svg, encoding="unicode")


def _draw(root, row, affinity, local, *, validation=False):
    """Render labels in native Newick order, retaining each edge's original support."""
    q = row["query"]
    wd = root / "trees" / q
    tips = _tips(wd)
    path = (
        root / "iqtree-validation" / f"{q}.treefile" if validation else wd / "tree.nwk"
    )
    tree = toytree.tree(path, internal_labels="name" if validation else "support")
    names = tree.get_tip_labels()
    if tree.ntips != len(tips) or set(names) != set(tips):
        raise TwigError(f"{q}: tree and tip table have different identifiers")
    labels, colors = [], []
    for tip in names:
        r = tips[tip]
        key = r["assembly"], r["protein"]
        is_query = key == (row["assembly"], row["protein"])
        labels.append(
            escape(f"{r['assembly'].replace('_',' ')} | {r['gene'] or r['protein']}")
            + (" [query]" if is_query else "")
        )
        colors.append(
            "#a13d19"
            if r["assembly"] == affinity
            else "#244e89"
            if key in local
            else "#344951"
        )
    edges = []
    for n in tree:
        label = ""
        if not (n.is_leaf() or n.is_root()):
            if validation:
                label = n.name
            elif math.isfinite(n.support):
                label = f"{n.support:g}"
        edges.append(label)
    width = max(1050, 650 + max(map(len, labels)) * 8)
    canvas, _, _ = tree.draw(
        width=width,
        height=max(350, 21 * len(tips)),
        tip_labels=labels,
        tip_labels_colors=colors,
        tip_labels_style={"font-size": "12px"},
        edge_labels=edges,
        edge_labels_style={"font-size": "10px"},
        scale_bar=True,
        padding=50,
    )
    method = "IQ-TREE" if validation else "FastTree"
    supports = (
        "SH-aLRT / ultrafast bootstrap (%)"
        if validation
        else "local SH-like support (0–1)"
    )
    title = escape(f"{row['assembly'].replace('_',' ')} | {row['gene']}")
    file = "iqtree.html" if validation else "fasttree.html"
    (wd / file).write_text(
        f'<!doctype html><html lang="en"><meta charset="utf-8"><title>{title} | {method}</title>'
        '<style>body{font:16px/1.45 system-ui;color:#20343b;margin:1.5rem}figure{margin:0;overflow:auto}'
        '@media print{figure{overflow:visible}svg{max-width:100%;height:auto}}</style>'
        f'<main><a href="../../index.html">Block report</a><h1>{title}</h1><p>'
        f'Unrooted {method} protein tree · {len(tips)} tips · edge labels show {supports}. '
        'Branch lengths are substitutions per amino acid site.</p>'
        f'<p>Orange marks {escape(affinity.replace("_"," "))}. Blue marks other queried interval proteins. '
        'The focal query is labeled [query]. <a href="tips.tsv">Tip and protein identifiers</a></p>'
        f'<figure>{_svg(canvas)}</figure></main></html>',
        encoding="utf-8",
    )
