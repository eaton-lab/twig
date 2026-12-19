"""Read-only family refinement benchmark. Never publishes tree inputs or edits groups."""

import argparse
import csv
import gzip
import json
import math
import hashlib
import shutil
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

from twig.locus.annotation import _translate, _unique_fasta
from twig.seqlab.align_resolve import _guide, _NoGuide
from twig.seqlab.family_context import (
    _index,
    _checked,
    _match,
    _reference_loci,
    _reference_vote,
    _assess,
)
from twig.seqlab.protein_alignment import _protein_msa, _project
from twig.seqlab.homolog_blocks import _blocks
from twig.utils.provenance_schema import digest_file
from twig.utils import TwigError


def _table(path, rows):
    with path.open("x", newline="") as stream:
        w = None
        for r in rows:
            if not w:
                w = csv.DictWriter(
                    stream, fieldnames=list(r), delimiter="\t", lineterminator="\n"
                )
                w.writeheader()
            w.writerow(r)


def _call(*args):
    run = subprocess.run(list(map(str, args)), capture_output=True, text=True)
    if run.returncode:
        raise TwigError(f"{args[:2]}: {run.stderr[-1000:]}")


def _hits(query, db, tmp, external=False):
    output = tmp / ("external.tsv" if external else "hits.tsv")
    _call(
        "diamond",
        "blastp",
        "--quiet",
        "-p",
        1,
        "-q",
        query,
        "-d",
        db,
        "-o",
        output,
        "--max-target-seqs",
        12 if external else 80,
        "--evalue",
        "1e-8",
        "--outfmt",
        6,
        "qseqid",
        "sseqid",
        "bitscore",
        "qcovhsp",
        "scovhsp",
        "qstart",
        "sstart",
        "cigar",
    )
    with output.open() as src:
        for line in src:
            i, j, b, q, s, x, y, cigar = line.rstrip().split("\t")
            yield int(i), j, float(b), min(float(q), float(s)), int(x), int(y), cigar


def _mcl(size, edges, tmp, inflation, bonus):
    graph = tmp / "edges.abc"
    with graph.open("w") as f:
        for i in range(size):
            print(i, i, 1, file=f)
        for (i, j), score in sorted(edges.items()):
            print(i, j, round(score * bonus.get((i, j), 1), 6), file=f)
    result = tmp / "result"
    _call("mcl", graph, "--abc", "-I", inflation, "-te", 1, "-o", result)
    blocks = {}
    for k, row in enumerate(result.read_text().splitlines()):
        for num in row.split():
            i = int(num)
            if i in blocks:
                raise TwigError("MCL repeated a copy")
            blocks[i] = f"B{k+1:05}"
    if set(blocks) != set(range(size)):
        raise TwigError("MCL lost copies")
    return blocks


def _references(query, db, ids, tmp):
    scores = defaultdict(dict)
    for i, pid, bits, cov, *_ in _hits(query, db, tmp, True):
        if cov >= 50 and pid in ids:
            g = ids[pid]
            scores[i][g] = max(scores[i].get(g, 0), bits)
    return {i: g for i, hits in scores.items() if (g := _reference_vote(hits))}


def _network(query, tmp, names, protein, genomic, ref):
    db = tmp / "local.dmnd"
    _call("diamond", "makedb", "--quiet", "--in", query, "-d", db, "--threads", 1)
    self_scores = {}
    pairs = {}
    by_target = defaultdict(list)
    for i, other, bits, cov, x, y, cigar in _hits(query, db, tmp):
        j = int(other)
        if i == j:
            self_scores[i] = bits
        elif cov >= 30:
            key = tuple(sorted((i, j)))
            if key not in pairs or bits > pairs[key][0]:
                pairs[key] = (bits, i, j, x, y, cigar)
            if names[i].partition("__")[0] != names[j].partition("__")[0]:
                by_target[i, names[j].partition("__")[0]].append((j, bits))
    edges = {}
    weights = {}
    brackets = set()
    outer = set()
    for (i, j), (b, *_) in pairs.items():
        # Length-normalize the induced alignment graph per protein. This is
        # a local re-clustering control, independent of the global MCL graph.
        denom = math.sqrt(
            self_scores.get(i, 2 * len(protein[i]))
            * self_scores.get(j, 2 * len(protein[j]))
        )
        edges[i, j] = min(1, b / denom)
        if genomic:
            a, c = _LOCI.get(names[i]), _LOCI.get(names[j])
            if a and c and a[0][0] != c[0][0]:
                if _match(a[1], c[1]):
                    brackets.add((i, j))
                if _match(a[2], c[2]):
                    outer.add((i, j))
        elif i in ref and ref[i] == ref.get(j):
            brackets.add((i, j))
    for key in brackets:
        weights[key] = 2
    # Strongest unambiguous matches in each direction are proxy links for
    # checking the cost of a cut, never accepted transfer events.
    top = set()
    checks = []
    for (i, sample), candidates in by_target.items():
        best = sorted(candidates, key=lambda t: -t[1])
        if len(best) == 1 or best[0][1] > best[1][1]:
            top.add((i, best[0][0]))
        if genomic and len(best) > 1:
            row = _assess(names[i], [(names[j], bits) for j, bits in best], _LOCI)
            if row:
                checks.append(dict(target=sample, **row))
    mutual = {(i, j) for i, j in top if i < j and (j, i) in top}
    return edges, weights, outer, mutual, checks, pairs


def _align(tmp, folder, mode, partition, panel, seq, protein):
    """Compare codons for a fixed, deterministic subset, including orphan blocks."""
    chunks = defaultdict(list)
    for i in panel:
        chunks[partition[i]].append(i)
    output = {}
    for k, ids in enumerate(chunks.values()):
        aa = {str(i): protein[i] for i in ids}
        if len(ids) > 1 and len(set(aa.values())) > 1:
            with TemporaryDirectory(dir=tmp) as wd:
                aa = _protein_msa(aa, Path(wd), fast=True)
        nt = _project({str(i): seq[i] for i in ids}, aa)
        for i in ids:
            if nt[str(i)].replace("-", "") != seq[i]:
                raise TwigError("Preview altered coding sequence")
            output[i] = nt[str(i)]
    with gzip.open(folder / f"{mode}.nt.fa.gz", "xt") as f:
        for i, s in sorted(output.items()):
            f.write(f">{partition[i]}|{i}\n{s}\n")
    return output


def _measure(aligned, parts, common, pairs):
    """Restrict both gap and codon comparisons to the same rows within each intersection."""
    bases = gaps = correct = total = 0
    index = {
        i: [k for k in range(len(s) // 3) if s[3 * k : 3 * k + 3] != "---"]
        for i, s in aligned.items()
    }
    for ids in common.values():
        if len(ids) < 2:
            continue
        cells = len(set().union(*(index[i] for i in ids))) * len(ids)
        bases += cells
        gaps += cells - sum(len(index[i]) for i in ids)
    for key, (_, i, j, x, y, cigar) in pairs.items():
        if i not in aligned or j not in aligned or parts[i] != parts[j]:
            continue
        for a, b, c, d in _blocks(x, y, cigar, 4):
            u = index[i][a:b]
            v = index[j][c:d]
            if len(u) != b - a or len(v) != d - c:
                raise TwigError("Hit outside alignment")
            correct += sum(s == t for s, t in zip(u, v, strict=True))
            total += len(u)
    return dict(matched_cells=bases, gaps=gaps, seed_agree=correct, seed_codons=total)


def _one(task):
    g, path, sha, out, genomic, db, align = task
    start = monotonic()
    folder = out / g
    folder.mkdir()
    seqs = {k.split()[0]: s.upper() for k, s in _unique_fasta(_checked(path, sha))}
    valid = {}
    for pid, s in sorted(seqs.items()):
        aa = _translate(s).removesuffix("*")
        if (
            len(s) % 3 == 0
            and set(s) <= set("ACGT")
            and len(aa) >= 25
            and "*" not in aa
        ):
            valid[pid] = aa
    # Bound graph computation for unusually large families. Keep one actual
    # protein per parent before applying the cap, and account for every input.
    representatives = {}
    for pid in sorted(valid, key=lambda x: (-len(valid[x]), x)):
        locus = _LOCI[pid][0] if pid in _LOCI else pid
        representatives.setdefault(locus, pid)

    def order(s):
        return hashlib.sha256(s.encode()).digest()

    names = sorted(representatives.values(), key=order)[:2000]
    n = len(names)
    if n < 3 and not align:
        print(g, "insufficient intact representatives", flush=True)
        return [], []
    if n < 3:
        raise TwigError(f"{g}: too few intact representatives")
    protein = [valid[x] for x in names]
    seq = [seqs[x] for x in names]
    indices = {x: i for i, x in enumerate(names)}
    with TemporaryDirectory(dir=folder) as work:
        tmp = Path(work)
        query = tmp / "q.fa"
        query.write_text("".join(f">{i}\n{p}\n" for i, p in enumerate(protein)))
        ref = {} if genomic else _references(query, db, _REF, tmp)
        edges, weights, outer, mutual, checks, pairs = _network(
            query, tmp, names, protein, genomic, ref
        )
        _table(folder / "copy-checks.tsv", checks)
        if not align:
            return [], [dict(family=g, **r) for r in checks]
        graph_s = monotonic() - start
        assignments = {"whole": dict.fromkeys(range(n), "FULL")}
        times = {"whole": 0.0}
        for mode, inflation, boost in [
            ("low", 1.2, {}),
            ("high", 2.0, {}),
            ("context", 2.0, weights),
        ]:
            since = monotonic()
            assignments[mode] = _mcl(n, edges, tmp, inflation, boost)
            times[mode] = monotonic() - since
        since = monotonic()
        try:
            tree, seeds, guide = _guide({x: valid[x] for x in names}, 64, 100)
            (folder / "guide.nwk").write_text(tree + "\n")
            _table(
                folder / "tips.tsv",
                [dict(tip=f"S{i:04}", protein=p) for i, p in enumerate(seeds)],
            )
        except _NoGuide:
            guide = {}
        assignments["guide"] = {i: guide.get(p, ("",))[0] for i, p in enumerate(names)}
        times["guide"] = monotonic() - since
        # A missing guide placement remains explicitly unassigned. No other
        # method may benefit from evaluating a different set of focal copies.
        panel = [
            i for i in range(n) if assignments["guide"][i] and len(protein[i]) <= 2000
        ][:144]
        parts = {i: tuple(a[i] for a in assignments.values()) for i in panel}
        common = defaultdict(list)
        for i, key in parts.items():
            common[key].append(i)
        members = []
        for pid in sorted(seqs):
            i = indices.get(pid)
            state = (
                "ineligible_cds"
                if pid not in valid
                else "alternate_isoform"
                if pid in _LOCI and representatives[_LOCI[pid][0]] != pid
                else "over_cap"
                if i is None
                else "preview"
            )
            members.append(
                dict(
                    family=g,
                    protein=pid,
                    idx=i,
                    state=state,
                    matched_panel=i in parts,
                    locus=json.dumps(_LOCI[pid][0]) if pid in _LOCI else "",
                    reference=json.dumps(ref[i]) if i in ref else "",
                    **{k: a.get(i, "") for k, a in assignments.items()},
                )
            )
        _table(folder / "members.tsv", members)
        risk = mutual - set(weights)

        def separated(a, links):
            return sum(not a[i] or a[i] != a[j] for i, j in links)

        _table(
            folder / "links.tsv",
            (
                dict(
                    i=i,
                    j=j,
                    boosted=(i, j) in weights,
                    outer=(i, j) in outer,
                    reciprocal=(i, j) in mutual,
                    **{m: bool(a[i] and a[i] == a[j]) for m, a in assignments.items()},
                )
                for i, j in sorted(mutual | outer | set(weights))
            ),
        )
        rows = []
        for mode, a in assignments.items():
            since = monotonic()
            aligned = _align(tmp, folder, mode, a, panel, seq, protein)
            elapsed = monotonic() - since
            supports = Counter(a[i] for i in range(n) if a[i])
            samples = defaultdict(set)
            for i, block in a.items():
                if block:
                    samples[block].add(names[i].split("__")[0])
            repeated = sum(len(t) >= 3 for t in samples.values())
            rows.append(
                dict(
                    family=g,
                    method=mode,
                    inputs=len(seqs),
                    graph=n,
                    placed=sum(supports.values()),
                    blocks=len(supports),
                    largest=max(supports.values(), default=0),
                    multiassembly_blocks=repeated,
                    ref_placed=len(ref),
                    context_links=len(weights),
                    context_lost=separated(a, weights),
                    outer=len(outer),
                    outer_lost=separated(a, outer),
                    reciprocal=len(mutual),
                    reciprocal_lost=separated(a, mutual),
                    without_context=len(risk),
                    without_context_lost=separated(a, risk),
                    panel=len(panel),
                    graph_s=round(graph_s, 3),
                    split_s=round(times[mode], 3),
                    align_s=round(elapsed, 3),
                    **_measure(aligned, parts, common, pairs),
                )
            )
        print(
            g,
            len(seqs),
            n,
            len(panel),
            len(weights),
            len(checks),
            round(monotonic() - start, 2),
            flush=True,
        )
        return rows, [dict(family=g, **r) for r in checks]


def _main():
    global _LOCI, _REF
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared", type=Path, required=True)
    parser.add_argument("--families", type=Path, required=True)
    parser.add_argument("--groups", nargs="+")
    parser.add_argument("--pretrim", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("-o", type=Path, required=True)
    args = parser.parse_args()
    prepared = args.prepared.resolve()
    out = args.o.resolve()
    members = (args.families / "memberships.tsv").resolve()
    if any(out.is_relative_to(root) for root in (prepared, members.parent)):
        raise TwigError("Use a new directory outside the study inputs")
    out.mkdir(parents=True)
    runs = prepared / "orthogroups"
    receipt = json.loads((prepared / "prepare.json").read_text())
    groups = receipt["orthogroups"]
    mcl = _checked(
        members.parent / "twig-families.json", receipt["family_inference_sha256"]
    )
    _checked(members, json.loads(mcl.read_text())["memberships_sha256"])
    if digest_file(members) != groups["orthogroups_sha256"]:
        raise TwigError("Family membership has changed since prepare")
    manifest = _checked(runs / "manifest.tsv", groups["manifest_sha256"])
    with manifest.open() as stream:
        records = {r["orthogroup"]: r for r in csv.DictReader(stream, delimiter="\t")}
    genomic = not args.pretrim
    extra = []
    db = None
    _LOCI = {}
    _REF = {}
    if genomic:
        ranked = sorted(
            (g for g, r in records.items() if int(r["samples"]) >= 6 and r["path"]),
            key=lambda g: (-int(records[g]["members"]), g),
        )
        panel = args.groups or ranked[:20]
        # Enrich for small multicopy families without inspecting synteny or scores.
        extra = sorted(
            (
                g
                for g in ranked
                if 20 <= int(records[g]["members"]) <= 100
                and int(records[g]["samples"]) >= 10
                and g not in panel
            ),
            key=lambda g: hashlib.sha256(g.encode()).digest(),
        )[:100]
        _LOCI = _index(prepared, members, set(panel + extra), out)
    else:
        panel = args.groups
        if not panel:
            raise TwigError("Select pretrim families explicitly")
        pep, _REF = _reference_loci(prepared, receipt)
        print(
            "external", receipt["external_reference"]["assembly"], len(_REF), flush=True
        )
        if not _REF:
            raise TwigError("No linked external loci")
        db = out / "external.dmnd"
        _call("diamond", "makedb", "--in", pep, "-d", db, "--threads", args.workers)
    rows = []
    tests = []
    tasks = []
    for g in panel + extra:
        r = records[g]
        if genomic:
            path = runs / r["path"]
            sha = r["sha256"]
        else:
            path = args.pretrim / g / "pre.nt.fa"
            sha = digest_file(path)
            original = _checked(runs / r["path"], r["sha256"])
            if not {n.split()[0] for n, s in _unique_fasta(path)} <= {
                n.split()[0] for n, s in _unique_fasta(original)
            }:
                raise TwigError(f"{g}: pretrimmed copy outside family")
        tasks.append((g, path, sha, out, genomic, db, g in panel))
    _table(
        out / "inputs.tsv",
        [
            dict(family=g, path=str(p), sha256=sha, benchmark=main)
            for g, p, sha, _, _, _, main in tasks
        ],
    )
    import multiprocessing

    with ProcessPoolExecutor(
        args.workers, mp_context=multiprocessing.get_context("fork")
    ) as pool:
        for scores, cases in pool.map(_one, tasks):
            rows.extend(scores)
            tests.extend(cases)
    _checked(members, groups["orthogroups_sha256"])
    _table(out / "summary.tsv", rows)
    _table(out / "placements.tsv", tests)
    stats = {}
    for method in ("whole", "low", "high", "context", "guide"):
        block = [r for r in rows if r["method"] == method]
        totals = {
            k: round(sum(r[k] for r in block), 3)
            for k in block[0]
            if k not in {"family", "method"}
        }
        stats[method] = totals
        print(method, totals, flush=True)
    counts = {}
    for name in ("sequence", "combined", "local"):
        counts[name] = Counter(
            "untestable"
            if not t["outer"]
            else "unresolved"
            if not t[name]
            else "agree"
            if t[name] == t["outer"]
            else "disagree"
            for t in tests
        )
        print(name, counts[name])
    summary = dict(
        genomic=genomic,
        reference=(receipt.get("external_reference") or {}).get("assembly"),
        families=panel,
        comparison_families=len(extra),
        memberships_sha256=groups["orthogroups_sha256"],
        totals=stats,
        placements=counts,
        tools={name: shutil.which(name) for name in ("diamond", "mcl", "mafft")},
    )
    (out / "report.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    _main()
