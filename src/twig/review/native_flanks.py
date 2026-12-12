"""Compare native DNA flanks and local gene order for the 45 cross-contig pairs."""

import subprocess
from itertools import combinations
from twig.hgt.block_dna import _pieces, _chain

from twig.utils import TwigError


def _blast(path, program, a, b, fields, options):
    output = path / (a + "-" + b + "." + program + ".tsv")
    subprocess.run(
        [
            program,
            "-query",
            str(path / a),
            "-subject",
            str(path / b),
            "-outfmt",
            "6 " + fields,
            "-out",
            str(output),
            *options,
        ],
        check=True,
    )
    return [line.split() for line in output.read_text().splitlines()]


def _union(intervals):
    end = total = 0
    for a, b in sorted(intervals):
        total += max(0, b - max(end, a - 1))
        end = max(end, b)
    return total


def _dna(path, a, b, side, other_side=None):
    n = min(len(a), len(b))
    other_side = other_side or side
    flanks = [
        (s[-n:] if k == "up" else s[:n]) if n else ""
        for s, k in zip((a, b), (side, other_side))
    ]
    if side != other_side:
        side += "-" + other_side
    call = min((sum(s.count(x) for x in "ACGT") / n if n else 0) for s in flanks)
    blocks = []
    if n >= 100:
        for k, s in zip("ab", flanks):
            (path / (k + side)).write_text(">flank\n" + s + "\n")
        for qs, qe, ss, se, btop in _blast(
            path,
            "blastn",
            "a" + side,
            "b" + side,
            "qstart qend sstart send btop",
            ["-task", "blastn", "-word_size", "11", "-dust", "yes", "-evalue", "1e-10"],
        ):
            if int(qs) > int(qe):
                raise TwigError("Unexpected BLAST query orientation")
            for p in _pieces(int(qs), int(ss), 1 if int(se) >= int(ss) else -1, btop):
                if p[4] >= 100 and p[5] >= 0.70 * p[4]:
                    blocks.append(p)
    _, selected = _chain(blocks)
    chain = [blocks[i] for i in selected]
    return dict(
        bp=n,
        callable=call,
        coverage=min(sum(p[j + 1] - p[j] + 1 for p in chain) for j in (0, 2))
        / (n or 1),
        identity=sum(p[5] for p in chain) / max(1, sum(p[4] for p in chain)),
        any_coverage=max(
            _union([tuple(sorted(p[j : j + 2])) for p in blocks]) for j in (0, 2)
        )
        / (n or 1),
    )


def _protein(path, data):
    # Restrict matches to translated neighbors. The focal protein cannot anchor its own neighborhood.
    prots = {
        s: {int(i): v for i, v in data[s].items() if int(i) and v["aa"]} for s in "ab"
    }
    best = {}
    all_hits = set()
    metrics = {}
    for s in "ab":
        (path / (s + ".faa")).write_text(
            "".join(f">g{i}\n{v['aa']}\n" for i, v in prots[s].items())
        )
    if all(prots.values()):
        for s, d in (("a", "b"), ("b", "a")):
            ranks = {}
            for q, t, ident, ql, tl, qs, qe, ts, te, score in _blast(
                path,
                "blastp",
                s + ".faa",
                d + ".faa",
                "qseqid sseqid pident qlen slen qstart qend sstart send bitscore",
                ["-evalue", "1e-5", "-seg", "yes"],
            ):
                i, j = int(q[1:]), int(t[1:])
                cov = min(
                    (int(qe) - int(qs) + 1) / int(ql), (int(te) - int(ts) + 1) / int(tl)
                )
                if float(ident) < 50 or cov < 0.7:
                    continue
                all_hits.add((i, j) if s == "a" else (j, i))
                ranks.setdefault(i, {})[j] = max(
                    ranks.get(i, {}).get(j, 0), float(score)
                )
                if s == "a":
                    metrics.setdefault((i, j), (float(ident), cov))
            for i, hits in ranks.items():
                order = sorted(hits, key=hits.get, reverse=True)
                if len(order) == 1 or hits[order[1]] < 0.95 * hits[order[0]]:
                    best[s, i] = order[0]
    anchors = []
    for (s, i), j in best.items():
        if s != "a" or best.get(("b", j)) != i or i * j < 0:
            continue
        if (prots["a"][i]["strand"] == data["a"][0]["strand"]) != (
            prots["b"][j]["strand"] == data["b"][0]["strand"]
        ):
            continue
        anchors.append((i, j))
    # Preserve order when several homologs in the local window cross one another.
    anchors = sorted(anchors)
    chain = max(
        (
            c
            for n in range(len(anchors) + 1)
            for c in combinations(anchors, n)
            if all(x[1] < y[1] for x, y in zip(c, c[1:]))
        ),
        key=len,
    )
    detail = [
        dict(
            offset_a=i,
            offset_b=j,
            gene_a=prots["a"][i]["gene"],
            gene_b=prots["b"][j]["gene"],
            pid=metrics.get((i, j), ("", ""))[0],
            min_protein_coverage=metrics.get((i, j), ("", ""))[1],
            collinear_reciprocal=(i, j) in chain,
        )
        for i, j in sorted(all_hits)
    ]
    return (
        chain,
        all_hits,
        min(sum(i * k > 0 for i in prots[s]) for s in "ab" for k in (-1, 1)),
        detail,
    )


def _compare(path, a, b):
    """Separate strong bilateral matches from one-sided support and missing evidence."""
    data = {"a": a, "b": b}
    a, b = a[0], b[0]
    sides = {k: _dna(path, a[k], b[k], k) for k in ("up", "down")}
    anchors, hits, available, details = _protein(path, data)
    adequate = all(s["bp"] >= 5000 and s["callable"] >= 0.9 for s in sides.values())
    strong = [
        k for k, v in sides.items() if v["coverage"] >= 0.80 and v["identity"] >= 0.98
    ]
    state = "Unresolved neighborhood"
    if not adequate:
        state = "Insufficient callable flank sequence"
    elif (
        len(strong) == 2
        and any(i < 0 for i, j in anchors)
        and any(i > 0 for i, j in anchors)
    ):
        state = "Shared block on both sides"
    elif len(strong) == 1:
        state = "One-sided shared flank"
    elif (
        all(v["any_coverage"] < 0.20 for v in sides.values())
        and available >= 2
        and not hits
    ):
        # A rearrangement may move matching DNA to the opposite flank.
        if all(
            _dna(path, a[k], b[j], k, j)["any_coverage"] < 0.20
            for k, j in (("up", "down"), ("down", "up"))
        ):
            state = "Distinct neighborhoods favor separate loci"
    loci = [
        {
            k: g[k]
            for k in (
                "gene",
                "contig",
                "strand",
                "start",
                "end",
                "chromosome",
                "contig_note",
            )
        }
        for g in (a, b)
    ]
    return dict(
        result=state,
        loci=loci,
        flanks=sides,
        neighbors=[h for h in details if h["collinear_reciprocal"]],
        neighbor_hits=len(hits),
    )
