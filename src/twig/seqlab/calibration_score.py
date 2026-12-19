"""Evaluate global partitions by frozen baseline family size and evidence class."""

import csv
import hashlib
from collections import defaultdict

import numpy as np
from loguru import logger

from twig.seqlab.family_context import _checked
from twig.utils import TwigError


def _bin(n, minimum):
    if n <= 20:
        return f"{minimum}-20"
    if n <= 100:
        return "21-100"
    if n <= 500:
        return "101-500"
    return "501+"


def _fold(g):
    return (
        "test" if hashlib.sha256(("global:" + g).encode()).digest()[0] % 2 else "train"
    )


def _sizes(labels, sample_index):
    """Count samples per cluster regardless of the number of copies."""
    # Intersected groups can lack samples, leaving gaps in the numeric codes.
    stride = int(sample_index.max()) + 1
    keys = np.unique(labels.astype(np.int64) * stride + sample_index)
    return np.bincount(keys // stride, minlength=len(labels))


def _signal(block, assembly_counts, idx, minimum):
    """Keep the focal copy with its distant match, native alternative and related hit."""
    q, d, n, r = block[idx].T
    linked = q == d
    native = linked & (q == n)
    complete = native & (q == r)
    return dict(
        pair=linked,
        trio=native,
        complete=complete,
        eligible=complete & (assembly_counts[q] >= minimum),
    )


def _best(rows, metric, original):
    training = [r for r in rows if r["fold"] == "train" and r[metric] != ""]
    if not training:
        return ""
    # Exact ties prefer the operational baseline, then the smaller inflation.
    return max(
        training,
        key=lambda r: (r[metric], -abs(r["inflation"] - original), -r["inflation"]),
    )["inflation"]


def _anchor_stats(by_family, indices):
    """Give each informative family equal influence within each class."""
    positives = by_family[0][indices]
    negatives = by_family[1][indices]
    n = int(np.isfinite(positives).sum())
    m = int(np.isfinite(negatives).sum())
    a = float(np.nanmean(positives)) if n else ""
    b = float(np.nanmean(negatives)) if m else ""
    return dict(
        families=len(indices),
        positive_n=n,
        negative_n=m,
        retained=a,
        separated=b,
        balanced=(a + b) / 2 if n and m else "",
    )


def _table(path, rows, fields=None):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=fields or list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def _score(
    args,
    out,
    original,
    grid,
    base,
    families,
    ids,
    samples,
    pairs,
    controls,
    *,
    contrasts=None,
    alleles=None,
):
    minimum = args.min_samples
    names = [p for _, p in ids]
    sample_index = np.unique(samples, return_inverse=True)[1]
    sizes = np.bincount(base, minlength=len(names))
    eligible = _sizes(base, sample_index) >= minimum
    chosen = np.flatnonzero(eligible)
    if not len(chosen):
        raise TwigError("No baseline families meet --min-samples")
    by_size = defaultdict(list)
    for i in chosen:
        for tag in ("all", _bin(sizes[i], minimum)):
            for split in ("full", _fold(families[i])):
                by_size[tag, split].append(i)
    data = {
        k: np.array(pairs.get(k, []), dtype=np.int32).reshape(-1, 2).T
        for k in ("together", "apart")
    }
    idx = np.array(controls, dtype=np.int32).reshape(-1, 4)
    cases = [
        dict(zip(("query", "distant", "native", "relative"), row, strict=True))
        for row in controls
    ]
    folds = np.array([_fold(families[i]) for i in idx[:, 0]])
    baseline = _signal(base, _sizes(base, sample_index), idx, minimum)["eligible"]
    strata = defaultdict(list)
    for j, i in enumerate(idx[:, 0]):
        for tag in (
            "all",
            _bin(sizes[base[i]], minimum) if eligible[base[i]] else "ineligible",
            "assembly:" + samples[i],
        ):
            for split in ("full", folds[j]):
                strata[tag, split].append(j)
    # Allelic pairs: fold by the baseline family of the first allele, and
    # report every sample as well as the whole panel.
    if alleles is not None:
        ax, ay = alleles["pairs"].T
        allele_strata = defaultdict(list)
        for j, (x, sample) in enumerate(zip(ax, alleles["samples"])):
            for tag in ("all", "sample:" + sample):
                for split in ("full", _fold(families[base[x]])):
                    allele_strata[tag, split].append(j)
        allele_strata = {k: np.array(v) for k, v in allele_strata.items()}
        allele_base = base[ax] == base[ay]
    allele_rows = []
    global_stats = []
    scores = []
    signals = []
    raw = []
    splits = []
    for r in grid:
        value = r["inflation"]
        labels = np.load(
            _checked(out / f"{value}.npy", r["sha256"]), allow_pickle=False
        )
        nsamples = _sizes(labels, sample_index)
        ok = nsamples[labels] >= minimum
        orig = eligible[base]
        merged = np.zeros(len(names), dtype=bool)
        split = np.zeros(len(names), dtype=bool)
        # Distinguish a gained neighbor from a baseline family losing members.
        merged[labels[base != base[labels]]] = True
        split[base[labels != labels[base]]] = True
        global_stats.append(
            dict(
                **r,
                eligible=int((nsamples >= minimum).sum()),
                eligible_proteins=int(ok.sum()),
                lost=int((orig & ~ok).sum()),
                gained=int((ok & ~orig).sum()),
                split=int(split[chosen].sum()),
                mixed=int(merged[nsamples >= minimum].sum()),
            )
        )
        ratios = []
        for kind in ("together", "apart"):
            a, b = data[kind]
            correct = (labels[a] == labels[b]) == (kind == "together")
            count = np.bincount(base[a], minlength=len(names))
            ok_count = np.bincount(base[a], weights=correct, minlength=len(names))
            ratios.append(
                np.divide(
                    ok_count, count, out=np.full(len(names), np.nan), where=count > 0
                )
            )
        allele_ratio = np.full(len(names), np.nan)
        if alleles is not None:
            together = labels[ax] == labels[ay]
            for (tag, fold), which in allele_strata.items():
                kept, was = together[which], allele_base[which]
                allele_rows.append(
                    dict(
                        inflation=value,
                        panel=tag,
                        fold=fold,
                        pairs=len(which),
                        together=int(kept.sum()),
                        gain=int((kept & ~was).sum()),
                        loss=int((~kept & was).sum()),
                        rate=float(kept.mean()),
                    )
                )
            # Within each parent family, the share of its allelic pairs that a
            # split would keep in one child (pairs already apart are skipped).
            inside = allele_base
            count = np.bincount(base[ax[inside]], minlength=len(names))
            kept = np.bincount(
                base[ax[inside]], weights=together[inside], minlength=len(names)
            )
            allele_ratio = np.divide(
                kept, count, out=np.full(len(names), np.nan), where=count > 0
            )
        retained = np.bincount(base[ok], minlength=len(names))
        mixed = np.bincount(base[merged[labels]], minlength=len(names))
        for (tag, fold), which in strata.items():
            measures = _signal(labels, nsamples, idx[which], minimum)
            kept = measures["eligible"]
            was = baseline[which]
            signals.append(
                dict(
                    inflation=value,
                    panel=tag,
                    fold=fold,
                    n=len(which),
                    **{k: int(v.sum()) for k, v in measures.items()},
                    gain=int((kept & ~was).sum()),
                    loss=int((~kept & was).sum()),
                    rate=float(kept.mean()),
                )
            )
        for (tag, fold), which in by_size.items():
            counts = _anchor_stats(ratios, which)
            scores.append(
                dict(
                    inflation=value,
                    panel=tag,
                    fold=fold,
                    **counts,
                    split=int(split[which].sum()),
                    copies=int(sizes[which].sum()),
                    below_minimum=int((sizes[which] - retained[which]).sum()),
                    in_mixed=int(mixed[which].sum()),
                )
            )
        if value > original:
            splits.extend(
                _children(
                    base,
                    labels,
                    sample_index,
                    sizes,
                    chosen,
                    families,
                    value,
                    ratios[0],
                    args,
                    allele_ratio,
                )
            )
        for i in chosen:
            raw.append(
                dict(
                    family=families[i],
                    size=int(sizes[i]),
                    inflation=value,
                    fold=_fold(families[i]),
                    retained=ratios[0][i],
                    separated=ratios[1][i],
                    eligible=int(retained[i]),
                    mixed=int(mixed[i]),
                    split=int(split[i]),
                )
            )
        for j, v in enumerate(_signal(labels, nsamples, idx, minimum)["eligible"]):
            cases[j][str(value)] = int(v)
    for j, c in enumerate(cases):
        c["fold"] = folds[j]
        c["family"] = families[idx[j, 0]]
        for k in ("query", "distant", "native", "relative"):
            c[k] = names[int(c[k])]
    picks = {}
    recommendations = []
    for tag in dict.fromkeys(tag for tag, _ in by_size):
        picks[tag] = {}
        for key, rows, metric in [
            ("signal", signals, "rate"),
            ("balanced", scores, "balanced"),
        ]:
            subset = [r for r in rows if r["panel"] == tag]
            value = _best(subset, metric, original)
            picks[tag][key] = value
            test = next(
                (r for r in subset if r["fold"] == "test" and r["inflation"] == value),
                {},
            )
            train = next(
                (r for r in subset if r["fold"] == "train" and r["inflation"] == value),
                {},
            )
            recommendations.append(
                dict(
                    panel=tag,
                    objective="hgt_retention"
                    if key == "signal"
                    else "neighborhood_balance",
                    inflation=value or "unassessed",
                    training_score=train.get(metric, ""),
                    test_score=test.get(metric, ""),
                    test_cases=test.get("n", test.get("families", "")),
                    test_eligible=test.get("eligible", ""),
                    test_positive=test.get("positive_n", ""),
                    test_negative=test.get("negative_n", ""),
                )
            )
    if allele_rows:
        subset = [r for r in allele_rows if r["panel"] == "all"]
        value = _best(subset, "rate", original)
        picks["all"]["alleles"] = value
        test = next(
            (r for r in subset if r["fold"] == "test" and r["inflation"] == value), {}
        )
        train = next(
            (r for r in subset if r["fold"] == "train" and r["inflation"] == value), {}
        )
        recommendations.append(
            dict(
                panel="all",
                objective="allele_retention",
                inflation=value or "unassessed",
                training_score=train.get("rate", ""),
                test_score=test.get("rate", ""),
                test_cases=test.get("pairs", ""),
                test_eligible=test.get("together", ""),
            )
        )
        _table(
            out / "alleles.tsv",
            allele_rows,
            "inflation panel fold pairs together gain loss rate".split(),
        )
    _table(out / "global.tsv", global_stats)
    _table(out / "neighborhoods.tsv", scores)
    _table(
        out / "signal.tsv",
        signals,
        "inflation panel fold n pair trio complete eligible gain loss rate".split(),
    )
    _split_report(
        out,
        splits,
        chosen,
        sizes,
        families,
        args,
        base,
        ids,
        sample_index,
        cases,
        original,
    )
    _table(
        out / "case-history.tsv",
        cases,
        [
            "query",
            "distant",
            "native",
            "relative",
            *(str(r["inflation"]) for r in grid),
            "fold",
            "family",
            "alignment_check",
        ],
    )
    if contrasts:
        _study_reports(out, cases, contrasts, grid)
    _table(out / "family-history.tsv", raw)
    _table(out / "recommendations.tsv", recommendations)
    logger.info(
        "Training picks across all sizes. Cross-clade comparison retention: {}. Neighborhood balance: {}. Allelic pair retention: {}.",
        picks["all"]["signal"] or "unassessed",
        picks["all"]["balanced"] or "unassessed",
        picks["all"].get("alleles") or "unassessed",
    )
    return picks


def _children(
    base,
    labels,
    sample_index,
    sizes,
    chosen,
    families,
    value,
    links,
    args,
    alleles=None,
):
    """Intersect new clusters with each parent before counting usable child samples."""
    # Do not let members pulled in from other parents prop up a small child.
    subset = np.flatnonzero(sizes[base] >= args.large)
    if not len(subset):
        return
    keys = base[subset].astype(np.int64) * len(base) + labels[subset]
    unique, parts, counts = np.unique(keys, return_inverse=True, return_counts=True)
    parts = parts.ravel()
    parents = unique // len(base)
    good = _sizes(parts, sample_index[subset])[: len(counts)] >= args.min_samples
    largest = np.zeros(len(base), dtype=int)
    np.maximum.at(largest, parents, counts)
    count = np.bincount(parents[good], minlength=len(base))
    kept = np.bincount(parents[good], weights=counts[good], minlength=len(base))
    for i in chosen[sizes[chosen] >= args.large]:
        fraction = kept[i] / sizes[i]
        evidence = links[i]
        if count[i] < 2:
            reason = "fewer_than_two_eligible_children"
        elif fraction < args.min_retained:
            reason = "low_copy_retention"
        elif np.isfinite(evidence) and evidence < args.min_retained:
            reason = "low_link_retention"
        elif (
            alleles is not None
            and np.isfinite(alleles[i])
            and alleles[i] < args.min_retained
        ):
            reason = "low_allele_retention"
        else:
            reason = "candidate" if np.isfinite(evidence) else "size_only"
        yield dict(
            family=families[i],
            proteins=int(sizes[i]),
            inflation=value,
            largest=int(largest[i]),
            children=int(count[i]),
            eligible=int(kept[i]),
            coverage=float(fraction),
            link_retention=float(evidence) if np.isfinite(evidence) else "",
            allele_retention=float(alleles[i])
            if alleles is not None and np.isfinite(alleles[i])
            else "",
            status=reason,
        )


def _split_report(
    out, splits, chosen, sizes, families, args, base, ids, sample_index, cases, original
):
    """Record suggested working groups without creating replacement memberships."""
    best = {}
    for row in splits:
        if row["status"] in ("candidate", "size_only"):
            name = row["family"]
            # Prefer the smallest worst-case alignment, breaking ties by
            # coverage and then by the gentlest increase in inflation.
            rank = (row["largest"], -row["eligible"], row["inflation"])
            if name not in best or rank < best[name][0]:
                best[name] = (rank, row)
    large = chosen[sizes[chosen] >= args.large]
    selection = []
    for i in large:
        group = families[i]
        if group in best:
            selection.append(best[group][1])
        else:
            selection.append(
                dict(family=group, proteins=int(sizes[i]), status="keep_parent")
            )
    fields = "family proteins inflation largest children eligible coverage link_retention allele_retention status".split()
    _table(out / "split-options.tsv", splits, fields)
    # Overlay the controls only after selecting a split. Otherwise held-out
    # HGT labels would influence the suggested alignment groups.
    tracked = {}
    for case in cases:
        case["alignment_check"] = "baseline_ineligible"
        if case[str(original)]:
            case["alignment_check"] = "parent_unchanged"
            if case["family"] in best:
                for key in ("query", "distant", "native", "relative"):
                    tracked[case[key]] = None
    # Every suggested parent retains all its members, even in tiny pieces.
    # A stable representative ID names the child only inside this parent.
    with (out / "alignment-members.tsv").open("w") as f:
        print(
            "family",
            "inflation",
            "child",
            "assembly",
            "protein_id",
            "eligible",
            sep="\t",
            file=f,
        )
        for v in sorted({row["inflation"] for _, row in best.values()}):
            labels = np.load(out / f"{v}.npy", allow_pickle=False)
            selected = np.zeros(len(base), dtype=bool)
            for i in large:
                if families[i] in best and best[families[i]][1]["inflation"] == v:
                    selected[i] = True
            children = defaultdict(list)
            for i in np.flatnonzero(selected[base]):
                children[base[i], labels[i]].append(i)
            for (parent, _), members in children.items():
                ok = len({sample_index[i] for i in members}) >= args.min_samples
                for i in members:
                    if ids[i][1] in tracked:
                        tracked[ids[i][1]] = (members[0], ok)
                    print(
                        families[parent],
                        v,
                        ids[members[0]][1],
                        *ids[i],
                        int(ok),
                        sep="\t",
                        file=f,
                    )
    for case in cases:
        if not case[str(original)] or case["family"] not in best:
            continue
        row = best[case["family"]][1]
        pieces = {tracked[case[k]] for k in ("query", "distant", "native", "relative")}
        if None in pieces:
            raise TwigError(
                "A baseline cross-clade comparison is missing from the proposed groups"
            )
        if len(pieces) > 1:
            status = "split_across_children"
        elif not next(iter(pieces))[1]:
            status = "below_coverage"
        else:
            status = "intact"
        case["alignment_check"] = status
        row["hgt_tested"] = row.get("hgt_tested", 0) + 1
        row["hgt_at_risk"] = row.get("hgt_at_risk", 0) + int(status != "intact")
    _table(
        out / "alignment-groups.tsv", selection, fields + ["hgt_tested", "hgt_at_risk"]
    )
    tested = sum(r.get("hgt_tested", 0) for r in selection)
    if tested:
        logger.info(
            "Child alignments alone would lose {} of {} baseline cross-clade comparisons in proposed splits. Inspect case-history.tsv.",
            sum(r.get("hgt_at_risk", 0) for r in selection),
            tested,
        )
    logger.info(
        "Suggested splits for {} of {} large families. Keep originals for HGT inference.",
        len(best),
        len(large),
    )


def _study_reports(out, cases, contrasts, grid):
    """Report all contrasts, including those that yielded no comparison sets."""
    rows = []
    counts = []
    cols = ["query", "distant", "native", "relative"]
    settings = [str(r["inflation"]) for r in grid]
    for key, (mode, indices) in contrasts.items():
        subset = [cases[i] for i in indices]
        rows.extend(dict(contrast=key, mode=mode, **r) for r in subset)
        for value in settings:
            n = len(subset)
            kept = sum(r[value] for r in subset)
            counts.append(
                dict(
                    contrast=key,
                    mode=mode,
                    inflation=value,
                    comparisons=n,
                    eligible=kept,
                    rate=kept / n if n else "unassessed",
                )
            )
    _table(
        out / "study-cases.tsv",
        rows,
        ["contrast", "mode", *cols, *settings, "fold", "family", "alignment_check"],
    )
    _table(out / "study-retention.tsv", counts)
