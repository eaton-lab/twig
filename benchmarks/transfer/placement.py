"""Measure true aligned codon pairs using ancestry rather than alignment agreement."""

import argparse
import gzip
import json
from collections import Counter
from pathlib import Path

from twig.locus.annotation import _unique_fasta
from twig.seqlab.frame_table import _codons, _projection

from .score import _index, _pairs, _read
from .simulate import _digest, _tsv


def _fasta(path):
    return {n.split()[0]: s.upper() for n, s in _unique_fasta(path)}


def _positions(name, seq, original, ids, intervals):
    """Return alignment columns and inherited site IDs via original base offsets."""
    retained = [i for a, b in intervals for i in range(a, b)]
    if len(ids) * 3 != len(original) or "".join(
        original[i] for i in retained
    ) != seq.replace("-", "").replace("!", ""):
        raise ValueError(f"{name} does not round-trip to the simulated CDS")
    cursor = 0
    for col, triplet in _codons(seq):
        count = sum(c not in "-!" for c in triplet)
        source = retained[cursor : cursor + count]
        cursor += count
        if set(triplet) <= set("ACGT") and len(triplet) == 3:
            # A displaced or chimeric triplet cannot be a true codon pairing.
            k = source[0]
            site = ids[k // 3] if k % 3 == 0 and source == [k, k + 1, k + 2] else -1
            yield col, site


def _counts(records):
    """Count all cross-sequence pairs in O(number of residues) space and time."""
    truth = Counter()
    aligned = Counter()
    correct = Counter()
    unresolved = 0
    added = 0
    for family, original, placed, unknown in records:
        unresolved += unknown
        for k in original:
            if k >= 0:
                truth[family, k] += 1
        for col, k in placed:
            aligned[col] += 1
            if k >= 0:
                correct[family, k, col] += 1
            else:
                added += 1
    tp = _pairs(correct)
    proposed = _pairs(aligned)
    total = _pairs(truth)
    return dict(
        correct=tp,
        proposed=proposed,
        possible=total,
        precision=tp / proposed if proposed else None,
        recall=tp / total if total else None,
        f1=2 * tp / (proposed + total) if proposed + total else None,
        unmapped=unresolved,
        nonhomologous=added,
    )


def _partition(rows, guide):
    """Subtract within-child pairs to isolate errors introduced across profiles."""
    children = set(guide["eligible"])
    grouped = {child: [] for child in children}
    for name, record in rows.items():
        child = guide["child"][name]
        if child in children:
            grouped[child].append(record)
    all_rows = _counts(rows.values())
    covered = _counts(x for group in grouped.values() for x in group)
    within = [_counts(group) for group in grouped.values()]
    strata = {"within": {}, "between": {}, "residual": {}}
    # Counts include each unordered pair only once. Residual means that
    # at least one member falls outside an eligible child of the guide.
    for key in ("correct", "proposed", "possible"):
        value = sum(m[key] for m in within)
        strata["within"][key] = value
        strata["between"][key] = covered[key] - value
        strata["residual"][key] = all_rows[key] - covered[key]
    return strata


def _column_map(raw, post):
    """Project whole codon columns using every retained row to resolve repeats."""
    if not post:
        return {}

    def columns(aln):
        size = len(aln[next(iter(post))])
        if size % 3 or any(len(aln[n]) != size for n in post):
            raise ValueError("Expected rectangular codon alignment")
        return [
            (i // 3 + 1, "".join(aln[n][i : i + 3] for n in post))
            for i in range(0, size, 3)
        ]

    return {i: col for i, (col, _) in _projection(columns(raw), columns(post)).items()}


def _measure(raw, post, trim, source, sites, copies, *, split=None):
    if not post.keys() <= raw.keys():
        raise ValueError("Unknown post-filter copy")
    before = []
    after = []
    colmap = _column_map(raw, post)
    for n, seq in raw.items():
        fid = copies[n]["family"]
        original = source[n]
        ids = sites[n]
        if len({k for k in ids if k >= 0}) != sum(k >= 0 for k in ids):
            raise ValueError("Repeated ancestral site in a copy")
        available = [
            k
            for i, k in enumerate(ids)
            if set(original[i * 3 : i * 3 + 3]) <= set("ACGT")
        ]
        rawsites = list(
            _positions(n, seq, original, ids, trim[n]["retained_intervals"])
        )
        before.append((fid, available, rawsites, 0))
        # Post-trimming can mask bases and drop repeated columns. Only credit
        # unambiguous projections. Keep excluded rows in the recall denominator.
        final = post.get(n, "")
        projected = colmap or {
            i: col for i, (col, _) in _projection(_codons(seq), _codons(final)).items()
        }
        callable_cols = {i for i, c in _codons(final) if set(c) <= set("ACGT")}
        placed = [
            (projected[i], k) for i, k in rawsites if projected.get(i) in callable_cols
        ]
        unknown = len(callable_cols) - len(placed)
        after.append((fid, available, placed, unknown))
    if split:
        split(dict(zip(raw, before, strict=True)))
    return _counts(before), _counts(after)


def _alignment_scores(root, arms, partial=False, confirm=False):
    histories, copies, _ = _index(root)
    selected = _read(root / "scores/panel.tsv")
    if confirm:
        wanted = {
            r["group"]
            for r in _read(root / "merges-test/within/methods.tsv")
            if r["mode"] == "adaptive" and r["selected"] == "current"
        }
        selected = [r for r in selected if r["group"] in wanted and r["guide"] == "1"]
        if not wanted or len(selected) != len(wanted):
            raise ValueError("Missing guided confirmation groups")
    with gzip.open(root / "data/truth/sites.jsonl.gz", "rt") as f:
        sites = dict(map(json.loads, f))
    source = {}
    for row in _read(root / "data/inputs/samples.tsv"):
        source.update(
            {
                row["assembly"] + "__" + k: v
                for k, v in _fasta(root / "data/inputs" / row["cds"]).items()
            }
        )
    metrics = []
    retention = []
    early = []
    strata = []
    pinned = {}
    for arm in arms:
        for row in selected:
            if arm != "standard" and row["guide"] != "1":
                continue
            g = row["group"]
            base = root / arm
            summary = base / "twig-post" / g / "family.json"
            if partial and not summary.exists():
                continue
            record = json.loads(summary.read_text())
            f = record["family"]
            if f[1] != "completed" and partial:
                continue
            if f[1] != "completed":
                raise ValueError(f"{g} {arm} did not finish: {f[1]}")
            # Resumed workers publish a pointer to an immutable attempt.
            if f[5]:
                base = (base / f[5]).parents[2]
                summary = base / "twig-post" / g / "family.json"
            pre = base / "twig-pre" / g / "pre.nt.fa"
            raw = base / "twig-align" / g / "aligned.nt.fa"
            post = summary.parent / "filtered.nt.fa"
            engine = json.loads(Path(str(raw) + ".engine.json").read_text())
            if (
                _digest(raw) != engine["output_sha256"]
                or _digest(pre) != engine["input_sha256"]
                or (f[6] and _digest(post) != f[6])
            ):
                raise ValueError(f"Bad alignment receipt {arm}/{g}")
            if pinned.setdefault(g, engine["input_sha256"]) != engine["input_sha256"]:
                raise ValueError(f"Different pretrim input for {g}")
            input_rows = _fasta(pre)
            aln = _fasta(raw)
            final = _fasta(post)
            if input_rows.keys() != aln.keys():
                raise ValueError("Missing raw alignment row")
            evidence = Path(str(pre) + ".homolog-blocks.json")
            if _digest(evidence) != engine["pre_evidence_sha256"]:
                raise ValueError("Pretrim evidence changed")
            trim = json.loads(evidence.read_text())["sequences"]

            def record_split(rows, method=arm, group=g, fid=row["families"]):
                path = root / "guided/twig-post" / group / "inputs.json"
                if not path.exists():
                    if partial:
                        return
                    raise ValueError(f"No child assignments for {group}")
                spec = json.loads(path.read_text())["guide"]
                for label, values in _partition(rows, spec).items():
                    strata.append(
                        dict(
                            group=group, family=fid, arm=method, stratum=label, **values
                        )
                    )

            scores = _measure(
                aln,
                final,
                trim,
                source,
                sites,
                copies,
                split=record_split if row["guide"] == "1" else None,
            )
            info = json.loads((summary.parent / "stages.json").read_text())
            guide = engine.get("family_calibration", {})
            main = histories[row["families"].split(",")[0]]
            if len(row["families"].split(",")) != 1:
                raise ValueError("Mixed histories require stratified scoring")
            for stage, data in zip(("raw", "post"), scores):
                metrics.append(
                    dict(
                        group=g,
                        arm=arm,
                        family=main["family"],
                        regime=main["regime"],
                        scenario=main["scenario"],
                        stage=stage,
                        pre_n=len(aln),
                        final_n=len(final),
                        coverage=f[2],
                        guided=int(guide.get("used", False)),
                        engine=engine["used"],
                        engine_s=engine["seconds"]["total"],
                        align_s=info["align-cds"]["seconds"],
                        elapsed_s=sum(x["seconds"] for x in info.values()),
                        **data,
                    )
                )
            # The child-first trial ends at the raw alignment. Compare only
            # families on which all three methods started with identical CDS.
            folder = root / "child-first" / g
            if arm == "guided" and (folder / "timing.json").is_file():
                timing = json.loads((folder / "timing.json").read_text())
                if timing["pre"] != engine["input_sha256"] or timing[
                    "output"
                ] != _digest(folder / "merged.fa"):
                    raise ValueError("Child-first evidence changed")
                local = _fasta(folder / "merged.fa")
                if local.keys() != aln.keys():
                    raise ValueError("Child-first ID mismatch")
                raw_score, _ = _measure(
                    local,
                    {},
                    trim,
                    source,
                    sites,
                    copies,
                    split=lambda rows: record_split(rows, "child-first"),
                )
                early.append(
                    dict(
                        group=g,
                        family=main["family"],
                        seconds=timing["seconds"],
                        **raw_score,
                    )
                )
            for n in _fasta(root / "prepared/orthogroups" / g / "input.cds.fa"):
                c = copies[n]
                retention.append(
                    dict(
                        group=g,
                        arm=arm,
                        family=c["family"],
                        protein=n,
                        assembly=c["assembly"],
                        locus=c["locus"],
                        observation=c["observation"],
                        pre=int(n in aln),
                        post=int(n in final),
                        eligible=int(n in final and f[2] == "eligible"),
                    )
                )
    out = root / "scores"
    suffix = "-partial" if partial else ""
    if confirm:
        suffix = "-confirmation" + suffix
    if early:
        _tsv(out / f"child-first{suffix}.tsv", early)
    if strata:
        _tsv(out / f"strata{suffix}.tsv", strata)
    if metrics:
        _tsv(out / f"placements{suffix}.tsv", metrics)
        _tsv(out / f"retention{suffix}.tsv", retention)
    print(f"Scored {len(metrics)//2} alignments")


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--confirm", action="store_true")
    parser.add_argument("--arms", nargs="+", default=["standard", "guided"])
    args = parser.parse_args()
    _alignment_scores(args.project, args.arms, args.partial, args.confirm)


if __name__ == "__main__":
    _main()
