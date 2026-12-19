"""Produce an offline, navigable block-evidence report."""

from html import escape
from itertools import combinations

from twig.hgt.tree_drawing import _draw


def _diagram(windows, genes, segments):
    """Draw homologous DNA ribbons and annotated genes in common anchor orientation."""

    def xpos(t, coord):
        w = windows[t]
        d = coord - w["lo"] if w["orientation"] == "+" else w["hi"] - coord
        return 175 + 660 * d / max(1, w["hi"] - w["lo"])

    panels = []
    for a, b in combinations(sorted(windows), 2):
        svg = [
            '<svg viewBox="0 0 865 108" role="img" aria-label="Pairwise DNA matches">'
        ]
        for r in segments:
            if (r["query"], r["target"], r["status"]) != (a, b, "chain"):
                continue
            x1, x2 = (xpos(a, r[k]) for k in ("qstart1", "qend1"))
            y1, y2 = (xpos(b, r[k]) for k in ("tstart1", "tend1"))
            svg.append(
                f'<polygon fill="#61a99e" opacity=".6" points="{x1:.1f},32 {x2:.1f},32 {y2:.1f},73 {y1:.1f},73"><title>{r["aligned"]:,} alignment columns; {r["identical"]:,} identical</title></polygon>'
            )
        for t, y in [(a, 29), (b, 76)]:
            svg.append(
                f'<text x="6" y="{y+5}" font-family="sans-serif" font-size="14">{escape(t.replace("_"," "))}</text><path d="M175 {y}h660" stroke="#35515b"/>'
            )
            for g in genes:
                if g["assembly"] != t:
                    continue
                x1, x2 = sorted(xpos(t, int(g[k])) for k in ("start1", "end1"))
                color = (
                    "#9f3e17"
                    if g["role"] == "focal"
                    else "#223d80"
                    if g["role"] == "neighbor"
                    else "#727a82"
                )
                svg.append(
                    f'<rect x="{x1:.1f}" y="{y-5}" width="{max(1,x2-x1):.1f}" height="10" fill="{color}"><title>{escape(g["gene"])} ({escape(g["role"])})</title></rect>'
                )
        panels.append("".join(svg) + "</svg>")
    return "".join(panels)


_PRINT_STYLE = """
@page { size: auto; margin: 16mm; }
@media print {
  body { max-width: none; margin: 0; padding: 0; font: 10pt/1.35 sans-serif; }
  h1 { font-size: 20pt; } h2 { font-size: 14pt; }
  h1, h2, h3, figcaption { break-after: avoid; }
  table { font-size: 8pt; width: 100%; } thead { display: table-header-group; }
  tr, svg { break-inside: avoid; } td, th { overflow-wrap: anywhere; }
  svg, img { display: block; max-width: 100%; }
  .screen-only { display: none; } a { color: inherit; }
}
"""


def _report(
    root,
    args,
    windows,
    genes,
    bounds,
    segments,
    trees,
    *,
    portable=False,
    validation=(),
):
    """Write an offline review with native coordinates, pairwise DNA ribbons and tree inputs."""

    def e(value):
        return escape(str(value), quote=True)

    def table(head, rows):
        return (
            "<table><thead><tr>"
            + "".join(f"<th>{e(c)}</th>" for c in head)
            + "</tr></thead><tbody>"
            + "".join(
                "<tr>" + "".join(f"<td>{c}</td>" for c in row) + "</tr>" for row in rows
            )
            + "</tbody></table>"
        )

    def link(path, label):
        return f'<a href="{e(path)}">{e(label)}</a>'

    local = {(r["assembly"], r["protein"]) for r in trees if r.get("protein")}
    tested = {r["query"] for r in validation}
    for row in trees:
        if row["tree"]:
            _draw(root, row, args.affinity_assembly, local)
        if row["query"] in tested:
            _draw(root, row, args.affinity_assembly, local, validation=True)
    inferred = sum(bool(r["tree"]) for r in trees)
    lines = [
        "<!doctype html><html lang=en><meta charset=utf-8><meta name='viewport' content='width=device-width, initial-scale=1'><title>Twig | Block comparison</title><style>body{font:16px system-ui;line-height:1.5;max-width:1100px;margin:3rem auto;padding:0 1rem;color:#203340}h1,h2{line-height:1.2}table{border-collapse:collapse;font-size:14px;margin:1rem 0;width:100%}td,th{text-align:left;border-bottom:1px solid #ccd9db;padding:.4rem}th{background:#eef3f3}a{color:#065b80}svg{background:#f6f8f8;max-width:100%}button{font:inherit;padding:.3rem .6rem;cursor:pointer}</style>",
        f"<style>{_PRINT_STYLE}</style><main>",
        f"<h1>{e(args.neighborhood)}</h1><p>Genomic block comparison · affinity assembly <i>{e(args.affinity_assembly.replace('_',' '))}</i></p>",
        f"<p><strong>Resolved windows {len(windows)} · Gene queries {len(trees)} · Trees inferred {inferred}</strong></p>",
        "<button type='button' class='screen-only' onclick='window.print()'>Print / Save PDF</button><h2>Genomic windows</h2>",
    ]
    lines.append(
        table(
            ("Sample", "Contig", "Between anchors (1-based)", "Orientation", "Models"),
            [
                (
                    e(t),
                    e(w["contig"]),
                    f'{w["inner_start1"]:,}–{w["inner_end1"]:,}',
                    e(w["orientation"]),
                    sum(
                        g["assembly"] == t and g["role"] in ("focal", "neighbor")
                        for g in genes
                    ),
                )
                for t, w in windows.items()
            ],
        )
    )
    lines.append(
        "<h2>DNA boundaries</h2><p>Coordinates are one-based on each original assembly. Facing matches bracket the unresolved sequence on both genomes. Internal matches can split a difference into several pieces. A bracket alone cannot establish the direction of change.</p>"
    )
    lines.append(
        "<p>Green ribbons connect collinear DNA matches. Orange marks the focal gene, blue the internal neighbors and gray the flanking anchors. Each window is scaled separately and oriented from the left anchor to the right. Hover for identifiers.</p>"
    )
    lines.append(_diagram(windows, genes, segments))
    lines.append(
        table(
            (
                "Source → comparator",
                "Feature",
                "Matched span / model span (bp)",
                "Finding",
                "Source gap / target gap (bp)",
            ),
            [
                (
                    e(r["query"]) + " → " + e(r["target"]),
                    e(r["gene"]),
                    f'{r["chain_span_bp"]:,} / {r["span_bp"]:,}',
                    e(r["finding"].replace("_", " ")),
                    f'{r["source_gap_bp"]} / {r["target_gap_bp"]}'
                    if r["source_gap_bp"] != ""
                    else "—",
                )
                for r in bounds
                if r["role"] in ("focal", "block")
            ],
        )
    )
    lines.append(
        "<p>"
        + " · ".join(
            link(p, label)
            for p, label in [
                ("boundaries.tsv", "Coordinates for every model"),
                ("chain-gaps.tsv", "Every gap between matches"),
                ("dna-segments.tsv", "All qualifying DNA segments"),
                ("models.tsv", "Genomic models"),
            ]
        )
        + "</p>"
    )
    lines.append(
        "<h2>Neighbor gene trees</h2><p>Each model and each bounding anchor was queried separately. An exclusive split contains the bait, a homolog of the tested affinity assembly and optionally other interval proteins. Local SH-like support ≥0.95 flags an affinity for review. Direction, orthology and physical transfer require separate evidence. A dash means a support value is unavailable. For a split containing other tips, support applies to that broader grouping. Each tree tip resolves to a protein in its tip table.</p>"
    )
    lines.append(
        f"<p>Protein search thresholds: {e(args.min_identity)}% identity and "
        f"{e(args.min_coverage)}% coverage of each protein. Trees sample up to "
        f"{e(args.copies_per_assembly)} loci per assembly plus qualifying block baits. "
        "MAFFT protein alignments and FastTree LG trees are available below.</p>"
    )
    groups = (
        ("Focal genes", {"focal"}),
        ("Internal neighbors", {"neighbor"}),
        ("Flanking controls", {"left_anchor", "right_anchor"}),
    )
    summary = []
    for label, roles in groups:
        subset = [r for r in trees if r["role"] in roles]
        summary.append(
            (
                label,
                len(subset),
                sum(bool(r["tree"]) for r in subset),
                sum(r["finding"] == "supported_affinity" for r in subset),
            )
        )
    lines.append(
        table(
            (
                "Query role",
                "Gene queries",
                "Trees inferred",
                "Supported exclusive splits",
            ),
            summary,
        )
    )
    lines.append(
        "<p>Counts refer to queries. Homologs in two interval-bearing genomes can "
        "yield two queries for the same neighboring locus.</p>"
    )
    lines.append(
        table(
            (
                "Query",
                "Sample and gene",
                "Role",
                "Tips / samples",
                "Affinity-assembly tips",
                "Finding",
                "Local support",
                "Evidence",
            ),
            [
                (
                    e(r["query"]),
                    e(r["assembly"]) + "<br>" + e(r["gene"]),
                    e(r["role"].replace("_", " ")),
                    f'{r["tips"]} / {r["samples"]}',
                    e(r["donor_tips"]),
                    e(r["finding"].replace("_", " ")),
                    e(r["sh_local"]) if r["sh_local"] != "" else "—",
                    (
                        link(f'trees/{r["query"]}/fasttree.html', "Labeled tree")
                        + " · "
                        + link(r["tree"], "Newick")
                        + " · "
                        + link(f'trees/{r["query"]}/aligned.fa', "alignment")
                        + " · "
                        if r["tree"]
                        else ""
                    )
                    + link(f'trees/{r["query"]}/tips.tsv', "tips"),
                )
                for r in trees
            ],
        )
    )
    if validation:
        lines.append(
            "<h2>Independent IQ-TREE checks</h2><p>Each test uses the same protein alignment "
            "and checks the exact unrooted split reported by FastTree. Shared sites are "
            "unambiguous amino acids in every member of the tested side. Only the listed "
            "queries were validated. A dash indicates unavailable support.</p>"
        )
        lines.append(
            table(
                (
                    "Query",
                    "Sample and gene",
                    "Shared sites",
                    "Same split",
                    "SH-aLRT (%)",
                    "UFBoot (%)",
                    "IQ-TREE evidence",
                ),
                [
                    (
                        e(r["query"]),
                        e(r["assembly"]) + "<br>" + e(r["gene"]),
                        r["shared_aa_columns"],
                        "Recovered" if r["IQTREE_same_split"] else "Absent",
                        "—" if r["IQTREE_SH_aLRT"] == "" else e(r["IQTREE_SH_aLRT"]),
                        "—" if r["IQTREE_UFBoot"] == "" else e(r["IQTREE_UFBoot"]),
                        link(f'trees/{r["query"]}/iqtree.html', "Labeled tree")
                        + " · "
                        + link(f'iqtree-validation/{r["query"]}.treefile', "Newick"),
                    )
                    for r in validation
                ],
            )
        )
        lines.append(
            "<p>"
            + link("iqtree-validation/split-comparison.tsv", "Exact split comparisons")
            + " · "
            + link(
                "iqtree-validation/verification.json",
                "IQ-TREE settings and input checksums",
            )
            + "</p>"
        )
    else:
        lines.append("<p>Independent IQ-TREE validation was not requested.</p>")
    lines.append(
        "<p>"
        + link("neighbor-trees.tsv", "Tree results and sampled splits")
        + " · "
        + link("search-inputs.tsv", "Proteome panel")
        + " · "
        + link("provenance.json" if portable else "run.json", "Methods and provenance")
        + "</p></main></html>"
    )
    (root / "index.html").write_text("\n".join(lines))
