"""Measure alignment partner disagreement without changing sequences or selection tests."""

import argparse
import json
import shutil
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.locus.annotation import _TABLE

from .placement import _fasta
from .score import _read
from .simulate import _digest, _tsv

# These disjoint clades are specified by the experimental design. No
# ancestral site labels or results of selection tests are used in placement.
CLADES = {"fore": "F1 F2 F3 F4", "a": "A1 A2", "b": "B1 B2", "ref": "R1 R2"}


def _protein(seq):
    return "".join(_TABLE[seq[i : i + 3]] for i in range(0, len(seq), 3))


def _place(query):
    """Rebuild the background without a whole lineage and then add it back."""
    root, batch, group, digest, exe = query
    src = root.parent / batch / "data" / group / "cds.fa"
    if _digest(src) != digest:
        raise ValueError(f"Input changed {src}")
    pep = {k: _protein(v) for k, v in _fasta(src).items()}
    if sorted(pep) != sorted(" ".join(CLADES.values()).split()):
        raise ValueError(f"Missing or unexpected copies in {group}")
    folder = root / "independent" / batch / group
    folder.mkdir(parents=True, exist_ok=True)
    notes = dict(batch=batch, group=group, source=digest)
    with TemporaryDirectory() as temp:
        tmp = Path(temp)
        for key, members in CLADES.items():
            out = folder / (key + ".aa.fa")
            if not out.exists():
                for held, name in [(True, "query"), (False, "others")]:
                    (tmp / name).write_text(
                        "".join(
                            f">{k}\n{v}\n"
                            for k, v in sorted(pep.items())
                            if (k in members.split()) == held
                        )
                    )
                command = [exe, "--thread", "1", "--quiet", "--amino", "--auto"]
                for args, path in [
                    (["others"], "backbone"),
                    (["--add", "query", "backbone"], "res"),
                ]:
                    with (tmp / path).open("w") as f:
                        subprocess.run(command + args, cwd=tmp, stdout=f, check=True)
                out.write_bytes((tmp / "res").read_bytes())
            rows = _fasta(out)
            if {k: v.replace("-", "") for k, v in rows.items()} != pep or len(
                {len(v) for v in rows.values()}
            ) != 1:
                raise ValueError(f"Changed residues {out}")
            notes[key] = _digest(out)
    return notes


def _placements(root, jobs):
    exe = shutil.which("mafft")
    if not exe:
        raise RuntimeError("Missing MAFFT")
    batches = sorted({r["batch"] for r in _read(root / "assignments.tsv")})
    todo = [
        (root, batch, r["group"], r["source"], exe)
        for batch in batches
        for r in _read(root.parent / batch / "design.tsv")
    ]
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        rows = list(pool.map(_place, todo))
    _tsv(root / "placements.tsv", rows)


def _coordinates(rows, source, step=3, masked=False):
    """Carry residue identity through gapping and masking, even in repeats."""
    if set(rows) != set(source) or len({len(v) for v in rows.values()}) != 1:
        raise ValueError("Different tips or unequal row lengths")
    columns = defaultdict(list)
    index = {}
    for name, row in rows.items():
        if len(row) % step:
            raise ValueError("Incomplete codon")
        seq = source[name]
        ordinal = 0
        for j in range(0, len(row), step):
            token = row[j : j + step]
            if token == "-" * step:
                continue
            if token != seq[ordinal * step : ordinal * step + step] and not (
                masked and token == "NNN"
            ):
                raise ValueError(f"Column {j} does not preserve {name} codon {ordinal}")
            if token != "NNN":
                index[name, ordinal] = j // step
                columns[j // step].append((name, ordinal))
            ordinal += 1
        if ordinal * step != len(seq):
            raise ValueError(f"Lost sequence in {name}")
    return columns, index


def _agree(index, left, right):
    """Require two observed residues on one column. Two masked cells never agree."""
    return left in index and right in index and index[left] == index[right]


def _measure(root, receipt, design, checks):
    """Predict partner changes using independent placements, then annotate from truth."""
    batch, g = receipt["batch"], receipt["group"]
    base = root.parent / batch
    folder = root / "independent" / batch / g
    src = base / "data" / g / "cds.fa"
    truth = base / "truth" / (g + ".json")
    joint = folder / "codon.nt.fa"
    if (
        _digest(src) != receipt["source"]
        or receipt["source"] != design["source"]
        or _digest(truth) != design["truth"]
        or checks[batch, g] != _digest(joint)
    ):
        raise ValueError(f"Changed input {batch} {g}")
    seqs = _fasta(src)
    peptides = {k: _protein(v) for k, v in seqs.items()}
    comp = base / "compare/control"
    local = _fasta(comp / (g + "-local.fa"))
    cols, _ = _coordinates(local, seqs)
    _, mask = _coordinates(_fasta(comp / (g + "-indels.fa")), seqs, masked=True)
    codon_rows = _fasta(joint)
    # If MACSE has inferred non-triplet changes the ordinal comparison
    # is undefined. Never reinterpret them as missing evidence of agreement.
    if any("!" in s for s in codon_rows.values()):
        return [], dict(batch=batch, group=g, status="frameshift")
    codon_cols, codon = _coordinates(codon_rows, seqs)
    added = {}
    for name in CLADES:
        path = folder / (name + ".aa.fa")
        if _digest(path) != receipt[name]:
            raise ValueError(f"Changed add-back placement {path}")
        added[name] = _coordinates(_fasta(path), peptides, step=1)[1]
    clade = {tip: key for key, names in CLADES.items() for tip in names.split()}
    votes = []
    for cells in cols.values():
        for left, right in combinations(cells, 2):
            a, i = left
            b, j = right
            # Count only experiments where one of the pair's clades was
            # held out. Scale a within-clade test to the same maximum.
            groups = {clade[a], clade[b]}
            changed = (
                sum(not _agree(added[k], left, right) for k in groups)
                * 2
                // len(groups)
            )
            flip = int(not _agree(codon, left, right))
            masked = int(not _agree(mask, left, right))
            same = peptides[a][i] == peptides[b][j]
            context = (len(cells) < len(seqs), same, len(groups) == 1)
            votes.append((left, right, context, masked, flip, changed, cells))
    t = json.loads(truth.read_text())
    sites = t["sites"]
    focal = set(t["focal"]["sites"])
    ancestral = t["root_size"]
    counts = Counter()
    for (a, i), (b, j), context, masked, flip, changed, cells in votes:
        x, y = sites[a][i], sites[b][j]
        location = (
            "focal"
            if x in focal or y in focal
            else "other_insert"
            if max(x, y) >= ancestral
            else "root"
        )
        # A true, amino-acid-changing pair is a useful proxy for the cost
        # of mistakenly suppressing genuinely divergent residues.
        state = (
            "true"
            if x == y
            else "mixed"
            if min(x, y) < ancestral <= max(x, y)
            else "wrong"
        )
        boundary = min(i, j, len(sites[a]) - i - 1, len(sites[b]) - j - 1) < 5
        paralog = {a[0], b[0]} == {"A", "B"}
        # Require the entire source clade in the primary column with one
        # true site identity. A coherent clade can still be misplaced relative
        # to outsiders. This truth annotation is never used in prediction.
        coherent = False
        if x != y and clade[a] != clade[b]:
            for tip, site in [(a, x), (b, y)]:
                copies = [sites[k][v] for k, v in cells if clade[k] == clade[tip]]
                if len(copies) == len(CLADES[clade[tip]].split()) and set(copies) == {
                    site
                }:
                    coherent = True
                    break
        counts[
            context, masked, flip, changed, location, state, boundary, paralog, coherent
        ] += 1
    records = []
    for (
        context,
        masked,
        flip,
        changed,
        location,
        state,
        boundary,
        paralog,
        coherent,
    ), n in counts.items():
        gap, same, within = context
        records.append(
            dict(
                batch=batch,
                group=g,
                gap=int(gap),
                same_aa=int(same),
                within=int(within),
                indels=masked,
                macse=flip,
                readd=changed,
                combined=2 * flip + changed,
                location=location,
                state=state,
                end=int(boundary),
                paralog=int(paralog),
                coherent=int(coherent),
                n=n,
            )
        )

    def score(columns):
        hits = Counter(
            sites[a][i] == sites[b][j]
            for cells in columns.values()
            for (a, i), (b, j) in combinations(cells, 2)
        )
        return hits[True], hits[False]

    tn, fn = score(cols)
    tc, fc = score(codon_cols)
    possible = sum(
        n * (n - 1) // 2
        for n in Counter(v for values in sites.values() for v in values).values()
    )
    return records, dict(
        batch=batch,
        group=g,
        status="ok",
        possible=possible,
        local_correct=tn,
        local_wrong=fn,
        codon_correct=tc,
        codon_wrong=fc,
        fragmented=design["fragmented"],
    )


def _labels(row):
    """Overlapping diagnostics describe costs. Only correct/wrong partition pairs."""
    correct = row["state"] == "true"
    yield "correct" if correct else "wrong"
    if correct:
        if row["paralog"]:
            yield "true_paralog"
        if not row["same_aa"]:
            yield "true_divergent"
        if row["end"]:
            yield "true_edge"
        if row["location"] != "root":
            yield "true_insert"
    else:
        yield "error_" + row["location"]
        if row["state"] == "mixed":
            yield "error_mixed"
        if not row["gap"]:
            yield "error_gapless"
        if row["same_aa"]:
            yield "error_conserved"
        if row["coherent"]:
            yield "error_coherent"
        if not row["within"]:
            yield "error_across"


def _weight(scores, budget):
    """Expected recall if ties are broken uniformly, with no use of site labels to order ties."""
    remaining = budget
    curve = {}
    for level, counts in sorted(scores.items(), reverse=True):
        if level <= 0 or remaining <= 0:
            break
        # The ceiling is a simulation diagnostic, never an operational cutoff.
        fraction = min(1.0, remaining / counts["correct"]) if counts["correct"] else 1.0
        curve[level] = fraction
        remaining -= fraction * counts["correct"]
    return curve


def _frontier(rows, batch):
    counts = Counter()
    masks = defaultdict(Counter)
    scores = defaultdict(lambda: defaultdict(Counter))
    methods = ("indels", "macse", "readd", "combined")
    for r in rows:
        n = r["n"]
        context = (r["group"], r["gap"], r["same_aa"], r["within"])
        masks[context]["total"] += n
        masks[context]["affected"] += n * r["indels"]
        for key in _labels(r):
            counts[key] += n
            for method in methods:
                scores[method][r[method]][key] += n
    # Match mask intensity within family, occupancy, amino-acid identity and
    # lineage context. The expectation avoids adding a random shuffle's noise.
    for r in rows:
        cell = masks[r["group"], r["gap"], r["same_aa"], r["within"]]
        if cell["affected"]:
            for key in _labels(r):
                scores["random"][1][key] += r["n"] * cell["affected"] / cell["total"]
    budget = scores["indels"][1]["correct"]
    report = []
    detail = []
    for method, levels in scores.items():
        weights = _weight(levels, budget)
        totals = Counter()
        for level, frac in weights.items():
            for key, value in levels[level].items():
                totals[key] += value * frac
        # Avoid calling a method better just because a broad alert list
        # happened to nominate a larger number of positions.
        report.append(
            dict(
                batch=batch,
                method=method,
                budget=budget,
                lost=totals["correct"],
                errors_found=totals["wrong"],
                error_recall=totals["wrong"] / counts["wrong"]
                if counts["wrong"]
                else 0,
                eligible_errors=sum(c["wrong"] for s, c in levels.items() if s > 0),
                eligible_cost=sum(c["correct"] for s, c in levels.items() if s > 0),
                abstain_pairs=(levels[0]["wrong"] + levels[0]["correct"])
                / (counts["wrong"] + counts["correct"]),
                weights=json.dumps(weights, sort_keys=True),
            )
        )
        for key, n in sorted(counts.items()):
            detail.append(
                dict(
                    batch=batch,
                    method=method,
                    kind=key,
                    total=n,
                    identified=totals[key],
                    fraction=totals[key] / n,
                )
            )
    return report, detail


def _score(root):
    receipts = _read(root / "placements.tsv")
    checks = {}
    for line in (root / "codon.sha256").read_text().splitlines():
        digest, path = line.split(maxsplit=1)
        checks[Path(path).parts[-3:-1]] = digest
    expected = {(r["batch"], r["group"]) for r in _read(root / "assignments.tsv")}
    if (
        set(checks) != expected
        or {(r["batch"], r["group"]) for r in receipts} != expected
        or len(receipts) != len(expected)
    ):
        raise ValueError("Incomplete joint or add-back alignment panel")
    summaries = []
    details = []
    part = []
    for batch in sorted({r["batch"] for r in receipts}):
        design = {r["group"]: r for r in _read(root.parent / batch / "design.tsv")}
        rows = []
        for r in receipts:
            if r["batch"] == batch:
                result, status = _measure(root, r, design[r["group"]], checks)
                part.append(status)
                rows.extend(result)
        _tsv(root / (batch + "-pairs.tsv"), rows)
        summary, detail = _frontier(rows, batch)
        # Reconcile independently reconstructed links with the archived
        # counts before trusting simulated diagnostic rates.
        prior = {
            (r["group"], r["arm"]): r for r in _read(root.parent / batch / "busted.tsv")
        }
        for status in part:
            if status["batch"] == batch and status["status"] == "ok":
                original = prior[status["group"], "local"]
                if any(
                    int(original[key]) != status[field]
                    for key, field in [
                        ("true", "local_correct"),
                        ("false", "local_wrong"),
                        ("possible", "possible"),
                    ]
                ):
                    raise ValueError(f"Unmatched primary alignment {status}")
        summaries.extend(summary)
        details.extend(detail)
    _tsv(root / "budget.tsv", summaries)
    _tsv(root / "categories.tsv", details)
    _tsv(
        root / "pair-status.tsv",
        [
            {
                key: r.get(key, "")
                for key in (
                    "batch",
                    "group",
                    "status",
                    "possible",
                    "local_correct",
                    "local_wrong",
                    "codon_correct",
                    "codon_wrong",
                    "fragmented",
                )
            }
            for r in part
        ],
    )


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--place", action="store_true")
    args = parser.parse_args()
    if args.place:
        _placements(args.root, args.jobs)
    else:
        _score(args.root)


if __name__ == "__main__":
    _main()
