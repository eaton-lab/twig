"""Calibrate sequence-only within-family MCL against held-out native neighborhoods."""

import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory
from time import monotonic

from family_context import _mcl, _network, _table
from twig.locus.annotation import _translate, _unique_fasta
from twig.seqlab.family_context import _checked, _match, _markers
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_VALUES = (0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.5, 3.0)


def _order(s):
    return hashlib.sha256(s.encode()).digest()


def _pairs(present_samples, anchors):
    """Find reciprocal unique brackets and crossed pairs of two such tracks."""
    # Compare only genes sharing a possible marker, never across identical samples.
    by_marker = defaultdict(list)
    scores = defaultdict(dict)
    for i, flanks in enumerate(anchors):
        possible = {j for marker in flanks for j in by_marker[marker]}
        for j in possible:
            if present_samples[i] != present_samples[j] and (
                s := _match(flanks, anchors[j])
            ):
                scores[i, present_samples[j]][j] = scores[j, present_samples[i]][i] = s
        for marker in flanks:
            by_marker[marker].append(i)
    best = {}
    for key, targets in scores.items():
        high = max(targets.values())
        if list(targets.values()).count(high) == 1:
            best[key] = max(targets, key=targets.get)
    tracks = defaultdict(list)
    for (i, sample), j in best.items():
        if present_samples[i] < sample and best.get((j, present_samples[i])) == i:
            tracks[present_samples[i], sample].append((i, j))
    positives = set()
    negatives = set()
    for pair, matches in tracks.items():
        for i, j in matches:
            positives.add(tuple(sorted((i, j))))
        for (i, j), (k, h) in combinations(matches, 2):
            # An alternative supported by any bilateral bracket is ambiguous.
            if h not in scores[i, pair[1]] and j not in scores[k, pair[1]]:
                negatives.update([tuple(sorted((i, h))), tuple(sorted((k, j)))])
    if positives & negatives:
        raise TwigError("Conflicting evaluation pairs")
    return positives, negatives


def _one(task):
    group, subset, fold, path, pin, loci, out = task
    seq = {}
    for header, dna in _unique_fasta(_checked(path, pin)):
        name = header.split()[0]
        dna = dna.upper()
        if len(dna) % 3 or set(dna) - set("ACGT"):
            continue
        aa = _translate(dna).removesuffix("*")
        if len(aa) >= 25 and "*" not in aa:
            seq[name] = aa
    chosen = {}
    for n in sorted(seq, key=lambda n: (-len(seq[n]), n)):
        chosen.setdefault(loci[n][0] if n in loci else n, n)
    names = sorted(chosen.values(), key=_order)[:2000]
    if len(names) < 3:
        return []
    present_samples = [n.partition("__")[0] for n in names]
    anchors = [loci[n][1] if n in loci else {} for n in names]
    positives, negatives = _pairs(present_samples, anchors)
    size = len(names)
    results = []
    with TemporaryDirectory(dir=out) as wd:
        tmp = Path(wd)
        query = tmp / "query.fa"
        query.write_text("".join(f">{i}\n{seq[n]}\n" for i, n in enumerate(names)))
        # Neighborhoods are for scoring only. All inflations see identical edges.
        edges, _, _, rbh, _, _ = _network(
            query, tmp, names, [seq[n] for n in names], False, {}
        )
        blocks = {}
        for val in _VALUES:
            start = monotonic()
            block = (
                _mcl(size, edges, tmp, val, {})
                if val
                else dict.fromkeys(range(size), "FULL")
            )
            elapsed = monotonic() - start
            blocks[str(val)] = block
            counts = Counter(block.values())
            samples = defaultdict(set)
            for i, t in enumerate(present_samples):
                samples[block[i]].add(t)

            def cuts(pairs):
                return sum(block[i] != block[j] for i, j in pairs)

            results.append(
                dict(
                    family=group,
                    panel=subset,
                    fold=fold,
                    inflation=val,
                    n=size,
                    blocks=len(counts),
                    largest=max(counts.values()),
                    under_six=sum(len(samples[block[i]]) < 6 for i in range(size)),
                    positive=len(positives),
                    lost=cuts(positives),
                    negative=len(negatives),
                    separated=cuts(negatives),
                    rbh=len(rbh),
                    cut=cuts(rbh),
                    seconds=round(elapsed, 4),
                )
            )
        with gzip.open(out / f"{group}.tsv.gz", "xt") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["protein", *blocks])
            for i, n in enumerate(names):
                writer.writerow([n, *(b[i] for b in blocks.values())])
        with gzip.open(out / f"{group}.labels.tsv.gz", "xt") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["first", "second", "expectation"])
            for label, pairs in (("together", positives), ("separate", negatives)):
                for i, j in sorted(pairs):
                    writer.writerow([names[i], names[j], label])
    return results


def _stats(rows):
    """Give each family a vote in each class for which it has evidence."""

    def ratio(num, den):
        scores = [r[num] / r[den] for r in rows if r[den]]
        return mean(scores) if scores else None

    lost = ratio("lost", "positive")
    split = ratio("separated", "negative")
    return dict(
        n=len(rows),
        positive_families=sum(r["positive"] > 0 for r in rows),
        negative_families=sum(r["negative"] > 0 for r in rows),
        retain=None if lost is None else 1 - lost,
        split=split,
        balanced=None if lost is None or split is None else (1 - lost + split) / 2,
        reciprocal_cut=ratio("cut", "rbh"),
        under_six=ratio("under_six", "n"),
        total_under_six=sum(r["under_six"] for r in rows),
        copies=sum(r["n"] for r in rows),
        seconds=sum(r["seconds"] for r in rows),
    )


def _select(records):
    """Fit only on calibration groups. Break ties towards less splitting."""
    train = [r for r in records if r["fold"] == "train" and r["balanced"] is not None]
    if not train:
        raise TwigError("No two-class calibration evidence")
    safe = [r for r in train if r["retain"] >= 0.98 and r["reciprocal_cut"] <= 0.05]

    def winner(candidates):
        return max(candidates, key=lambda r: (r["balanced"], -r["inflation"]))[
            "inflation"
        ]

    return dict(balanced=winner(train), guarded=winner(safe))


def _read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _main(root, archive, out, workers):
    out.mkdir()
    pin = json.loads((archive / "report.json").read_text())["memberships_sha256"]
    members = _checked(root / "families/memberships.tsv", pin)
    prep = root / "prepared"
    meta = json.loads((prep / "prepare.json").read_text())["orthogroups"]
    if meta["orthogroups_sha256"] != pin:
        raise TwigError("Family receipts disagree")
    manifest = _checked(prep / "orthogroups/manifest.tsv", meta["manifest_sha256"])
    families = {
        r["orthogroup"]: r
        for r in _read(manifest)
        if r["path"] and int(r["samples"]) >= 6
    }
    assigned = {
        r["protein_id"]: r["orthogroup"]
        for r in _read(members)
        if r["orthogroup"] in families
    }
    panel = {
        r["family"]: "large" if r["benchmark"] == "True" else "small"
        for r in _read(archive / "inputs.tsv")
    }
    candidates = {
        g
        for g, r in families.items()
        if 12 <= int(r["members"]) <= 150 and g not in panel
    }
    loci = defaultdict(dict)
    with gzip.open(archive / "loci.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            key = r["assembly"], r["contig"], r["gene"]
            for pid in r["proteins"].split(","):
                g = assigned.get(pid)
                if g not in panel and g not in candidates:
                    continue
                markers = {int(i): a for i, a in json.loads(r["neighbors"]).items()}
                loci[g][pid] = (
                    key,
                    {**_markers(markers, g), **_markers(markers, g, True)},
                )
    # Enrich for two-track test cases by a fixed hash, without inspecting MCL results.
    for g in sorted(candidates, key=_order):
        values = dict(loci[g].values())
        if _pairs([v[0] for v in values], list(values.values()))[1]:
            panel[g] = "paired"
            if len(panel) >= 280:
                break
    tasks = []
    for tag in ("large", "small", "paired"):
        names = sorted(
            (g for g in panel if panel[g] == tag), key=lambda g: _order("fold:" + g)
        )
        for i, g in enumerate(names):
            r = families[g]
            tasks.append(
                (
                    g,
                    tag,
                    "test" if i % 2 else "train",
                    manifest.parent / r["path"],
                    r["sha256"],
                    loci[g],
                    out,
                )
            )
    print(Counter(panel.values()), flush=True)
    rows = []
    with ProcessPoolExecutor(workers) as pool:
        for i, block in enumerate(pool.map(_one, tasks), 1):
            rows.extend(block)
            if i % 20 == 0:
                print(i, len(tasks), flush=True)
    _table(out / "scores.tsv", rows)
    stats = []
    for fold in ("train", "test"):
        for tag in ("all", "large", "small", "paired"):
            for val in _VALUES:
                selected = [
                    r
                    for r in rows
                    if r["fold"] == fold
                    and r["inflation"] == val
                    and (tag == "all" or r["panel"] == tag)
                ]
                if selected:
                    stats.append(
                        dict(fold=fold, panel=tag, inflation=val, **_stats(selected))
                    )
    choice = _select([r for r in stats if r["panel"] == "all"])
    _table(out / "summary.tsv", stats)
    _checked(members, pin)
    print(choice, flush=True)
    (out / "selection.json").write_text(
        json.dumps(
            dict(
                **choice,
                memberships=pin,
                archive=digest_file(archive / "loci.tsv.gz"),
                scores=digest_file(out / "scores.tsv"),
                skipped=sorted(set(panel) - {r["family"] for r in rows}),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("-o", type=Path, required=True)
    args = parser.parse_args()
    _main(args.root, args.archive, args.o, args.workers)
