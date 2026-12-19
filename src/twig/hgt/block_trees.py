"""Screen every annotated gene in a bracket with query-centered protein trees."""

import math
from collections import defaultdict

import toytree

from twig.hgt.hgt_evidence import _protein_search, _run, _table
from twig.hgt.neighborhood import _maps
from twig.hgt.progress import _run_items
from twig.locus.annotation import _open, _unique_fasta
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader


def _parents(path, wanted=None):
    """Resolve protein aliases to contig-scoped genes, excluding ambiguous assignments."""
    result = {}
    with _open(path) as f:
        for r in DictReader(f, delimiter="\t"):
            # A repeated bare gene ID on different chromosomes is a different locus.
            key = (r["contig"], r["source_gene_id"])
            if all(key):
                for pid in (r["protein_id"], r.get("source_protein_id")):
                    if pid:
                        if pid in result and result[pid] != key:
                            result[pid] = None
                        else:
                            result[pid] = key
    return (
        result if wanted is None else {p: k for p, k in result.items() if k in wanted}
    )


def _queries(args, genes, samples, root):
    """Select one reproducible protein per local model while retaining unlinked models."""
    queries = []
    for assembly in sorted({r["assembly"] for r in genes}):
        rows = [r for r in genes if r["assembly"] == assembly]
        parents = _parents(
            _maps(args.parent_maps, assembly), {(r["contig"], r["gene"]) for r in rows}
        )
        choices = defaultdict(list)
        for h, s in _unique_fasta(samples[assembly][0]["pep"]):
            pid = h.split()[0]
            if parents.get(pid) and s.rstrip("*"):
                choices[parents[pid]].append((pid, s.rstrip("*")))
        for r in rows:
            opts = sorted(
                choices[r["contig"], r["gene"]], key=lambda x: (-len(x[1]), x[0])
            )
            pid, seq = opts[0] if opts else ("", "")
            queries.append(
                dict(
                    query=f"q{len(queries)+1:02}",
                    assembly=assembly,
                    gene=r["gene"],
                    role=r["role"],
                    protein=pid,
                    sequence=seq,
                )
            )
    (root / "baits.fa").write_text(
        "".join(f">{q['query']}\n{q['sequence']}\n" for q in queries if q["protein"])
    )
    return queries


def _search_assembly(args, root, samples, assembly, baits):
    """Search one proteome and cap paralog sampling after grouping transcript isoforms."""
    wd = root / "search" / assembly
    wd.mkdir(parents=True)
    pep = samples[assembly][0]["pep"]
    mp = _maps(args.parent_maps, assembly)
    hits = _protein_search(args, wd, pep, root / "baits.fa")
    parents = _parents(mp)
    keep = set()
    query_hits = {}
    for query, rows in hits.items():
        loci = {}
        # Retain within-block baits even when their score ranks below the sampling cap.
        for r in sorted(
            rows,
            key=lambda r: (r["protein"] not in baits, -r["bitscore"], r["protein"]),
        ):
            pid = r["protein"]
            key = parents.get(pid) or ("", pid)
            loci.setdefault(key, (pid, key[1], r["bitscore"]))
        ranked = sorted(loci.values(), key=lambda v: (-v[2], v[0]))
        selected = [
            v
            for i, v in enumerate(ranked)
            if i < args.copies_per_assembly or v[0] in baits
        ]
        keep.update(v[0] for v in selected)
        query_hits[query] = (selected, len(loci))
    seqs = {
        h.split()[0]: s.rstrip("*")
        for h, s in _unique_fasta(pep)
        if h.split()[0] in keep
    }
    return (
        assembly,
        (query_hits, seqs),
        dict(
            assembly=assembly,
            pep=str(pep),
            pep_sha256=digest_file(pep),
            parent_map=str(mp),
            parent_sha256=digest_file(mp),
        ),
    )


def _affinity(tree, tips, focal, donor, local):
    """Inspect both sides of every unrooted edge, retaining the nearest mixed split."""
    all_tips = set(tips)
    donors = {k for k, v in tips.items() if v["assembly"] == donor}
    if tips[focal]["assembly"] == donor:
        return "query_belongs_to_affinity_assembly", "", ""
    options = []
    for node in tree:
        if node.is_root() or node.is_leaf():
            continue
        side = set(node.get_leaf_names())
        for members in (side, all_tips - side):
            if (
                focal not in members
                or not donors & members
                or len(all_tips - members) < 2
            ):
                continue
            others = members - local - donors
            support = float(node.support)
            options.append((len(others), len(members), tuple(sorted(members)), support))
    if not donors:
        return "no_qualifying_donor_hit", "", ""
    if not options:
        return "no_exclusive_split", "", ""
    others, _, members, support = min(options, key=lambda v: (v[0], v[1], v[2]))
    if others:
        state = "other_tips_in_split"
    elif not math.isfinite(support):
        return "unassessed_edge_support", "", ",".join(members)
    elif support >= 0.95:
        state = "supported_affinity"
    else:
        state = "weak_exclusive_split"
    return state, round(support, 3) if math.isfinite(support) else "", ",".join(members)


def _assess_tree(path, tips, focal, donor, local):
    """Read numeric edge supports even when identical copies have unlabeled edges."""
    tree = toytree.tree(path, internal_labels="support")
    if set(tree.get_tip_labels()) != set(tips):
        raise TwigError(f"{path}: tree and sampled proteins differ")
    return _affinity(tree, tips, focal, donor, local)


def _neighbor_trees(args, root, samples, genes):
    """Build independent per-bait alignments and retain the evidence for every disposition."""
    queries = _queries(args, genes, samples, root)
    baits = {(q["assembly"], q["protein"]) for q in queries if q["protein"]}

    def work(t):
        return _search_assembly(args, root, samples, t, {p for s, p in baits if s == t})

    panel = {t: t for t in sorted(samples)} if baits else {}
    results = _run_items(
        root, "search proteomes", args.workers, panel, work, baits=len(baits)
    )
    db = {t: data for t, data, _ in results}
    _table(
        root / "search-inputs.tsv",
        "assembly pep pep_sha256 parent_map parent_sha256",
        [r for _, _, r in results],
    )

    def infer(q):
        key = q["query"]
        wd = root / "trees" / key
        wd.mkdir(parents=True)
        tips, fasta, capped, local, focal = {}, [], [], set(), None
        for t, (hits, seqs) in db.items():
            selected, n = hits.get(key, ([], 0))
            if n > len(selected):
                capped.append(t)
            for pid, gene, score in selected:
                tip = f"t{len(tips)+1:03}"
                tips[tip] = dict(
                    tip=tip, assembly=t, protein=pid, gene=gene, bitscore=score
                )
                fasta.append(f">{tip}\n{seqs[pid]}\n")
                if (t, pid) in baits:
                    local.add(tip)
                if (t, pid) == (q["assembly"], q["protein"]):
                    focal = tip
        _table(wd / "tips.tsv", "tip assembly protein gene bitscore", tips.values())
        (wd / "homologs.fa").write_text("".join(fasta))
        tip_samples = {v["assembly"] for v in tips.values()}
        donor_hits = sum(v["assembly"] == args.affinity_assembly for v in tips.values())
        support, members, tree = "", "", ""
        if not q["protein"]:
            state = "no_linked_protein"
        elif not focal:
            state = "unassessed_missing_query_hit"
        elif len(tips) < 4 or len(tip_samples) < 3:
            state = "insufficient_sampling"
        else:
            _run(
                [
                    "mafft",
                    "--thread",
                    1,
                    "--retree",
                    1,
                    "--maxiterate",
                    0,
                    wd / "homologs.fa",
                ],
                wd,
                wd / "aligned.fa",
            )
            _run(
                ["FastTree", "-lg", "-seed", 12345, wd / "aligned.fa"],
                wd,
                wd / "tree.nwk",
            )
            state, support, members = _assess_tree(
                wd / "tree.nwk", tips, focal, args.affinity_assembly, local
            )
            tree = f"trees/{key}/tree.nwk"
        return {
            **{k: v for k, v in q.items() if k != "sequence"},
            "tips": len(tips),
            "samples": len(tip_samples),
            "donor_tips": donor_hits,
            "capped_samples": ",".join(capped),
            "finding": state,
            "sh_local": support,
            "split_tips": members,
            "tree": tree,
        }

    rows = _run_items(
        root,
        "assess neighboring genes",
        args.workers,
        {q["query"]: q for q in queries},
        infer,
    )
    _table(
        root / "neighbor-trees.tsv",
        "query assembly gene role protein tips samples donor_tips capped_samples finding sh_local split_tips tree",
        rows,
    )
    return rows
