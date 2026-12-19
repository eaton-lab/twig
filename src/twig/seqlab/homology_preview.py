"""Experimental, membership-preserving sensitivity inputs for adaptive post filters."""

from collections import Counter, defaultdict
from itertools import combinations, groupby, pairwise

from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab import codon_confidence
from twig.seqlab.frame_table import _projection
from twig.seqlab.local_homology import (
    _AA,
    _DNA,
    _columns,
    _read,
    _scan_alignment,
    _refine_edges,
    _block,
    _close_support,
)
from twig.seqlab.paralog_flanks import _by_assembly, _links, _protect
from twig.seqlab.enrichment_options import TERMINAL_MODES
from twig.seqlab.terminal_support import _terminals
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

MODES = (
    *codon_confidence.MODES,
    "insertions",
    *TERMINAL_MODES,
    "blocks",
    "copies",
    "combined",
    "paralog-insertions",
    "connected-insertions",
    "paralog-blocks",
)


def _inputs(root, label, trials):
    paths = [root / label / ("filtered." + ext + ".fa") for ext in ("nt", "aa")]
    for ext, path in zip(("nt", "aa"), paths):
        if digest_file(path) != trials[label][ext + "_sha256"]:
            raise TwigError(f"Changed {label} preview source: {path}")
    nt, aa = map(_read, paths)
    if set(nt) != set(aa) or any(len(nt[n]) != 3 * len(s) for n, s in aa.items()):
        raise TwigError("Unpaired NT and AA in homology preview")
    return nt, aa


def _runs(indices):
    for _, group in groupby(enumerate(sorted(indices)), lambda x: x[1] - x[0]):
        values = [x[1] for x in group]
        yield values[0], values[-1]


def _identity(a, b, cols, minimum):
    vals = [a[i] == b[i] for i in cols if a[i] in _AA and b[i] in _AA]
    return sum(vals) / len(vals) if len(vals) >= minimum else -1.0


def _anchored(aa, a, b, start, stop):
    """Require bilateral evidence outside the candidate in half-open coordinates."""
    return all(
        _identity(aa[a], aa[b], cols, 10) >= 0.50
        for cols in (
            range(max(0, start - 32), start),
            range(stop, min(stop + 32, len(aa[a]))),
        )
    )


def _connected(rows, group, cols):
    """Check that support within the proposed interval links every carrier."""
    from twig.locus.annotation import _TABLE

    # Two pairs can independently insert at the same position. Matching
    # flanks and within-pair similarity alone cannot connect the pairs.
    slices = {n: rows[n][3 * cols[0] : 3 * (cols[-1] + 1)] for n in group}
    groups = {n: {n} for n in group}
    for a, b in combinations(group, 2):
        x, y = slices[a], slices[b]
        same = sum(
            _TABLE[x[i : i + 3]] == _TABLE[y[i : i + 3]] for i in range(0, len(x), 3)
        )
        matches = sum(m == n for m, n in zip(x, y))
        if same >= 0.65 * len(cols) and matches >= len(x) * (
            1 if len(cols) == 1 else 0.72
        ):
            joined = groups[a] | groups[b]
            for n in joined:
                groups[n] = joined
    return len(groups[group[0]]) == len(group)


def _insertions(
    nt, expanded, proteins, samples, audit, *, paralogs=False, connected=False
):
    """Recover only internally anchored, sparse columns with replicated signal."""
    if set(nt) != set(expanded):
        audit["insertion_status"] = "different_tips"
        return {}
    names = sorted(nt)
    original = _columns(nt, names)
    mapping = _projection(_columns(expanded, names), original)
    if len(mapping) != len(original):
        audit["insertion_status"] = "ambiguous_projection"
        return {}
    audit["insertion_status"] = "assessed"
    counts = Counter(samples.values())
    groups = _by_assembly(samples) if paralogs else None
    # The two flanking retained columns fix the insertion's position. Never
    # restore an entire flanking gap or unmask a retained primary codon.
    additions = defaultdict(list)
    for (left, (after, _)), (right, _) in pairwise(mapping.items()):
        if right == left + 1:
            continue

        def carriers(pos):
            return tuple(
                n for n in names if expanded[n][3 * pos : 3 * pos + 3] != "---"
            )

        for group, positions in groupby(range(left, right - 1), carriers):
            cols = list(positions)
            if not 2 <= len(group) <= len(counts) // 2:
                continue
            multicopy = any(counts[samples[n]] != 1 for n in group)
            if multicopy and not paralogs:
                continue
            if any(
                proteins[n][i] not in _AA
                or not set(expanded[n][3 * i : 3 * i + 3]) <= _DNA
                for n in group
                for i in cols
            ):
                continue
            supported = set()
            for a, b in combinations(group, 2):
                if not _anchored(proteins, a, b, left, right - 1):
                    continue
                # Very short insertions offer little independent evidence.
                # Require an exact triplet match for a single-codon rescue.
                identity = _identity(proteins[a], proteins[b], cols, len(cols))
                bases = sum(
                    expanded[a][j] == expanded[b][j]
                    for i in cols
                    for j in range(3 * i, 3 * i + 3)
                )
                if identity >= 0.65 and bases >= 3 * len(cols) * (
                    1 if len(cols) == 1 else 0.72
                ):
                    supported.update((a, b))
            if supported == set(group):
                extra = {}
                if multicopy:
                    pairs = _links(
                        proteins, expanded, samples, groups, group, left, right - 1
                    )
                    if not pairs:
                        continue
                    extra["flank_matches"] = pairs
                if connected and not _connected(expanded, group, cols):
                    audit.setdefault("disconnected", []).append(
                        dict(
                            after=after,
                            start=cols[0] + 1,
                            end=cols[-1] + 1,
                            copies=list(group),
                        )
                    )
                    continue
                additions[after].extend(cols)
                audit["insertions"].append(
                    dict(
                        after=after,
                        start=cols[0] + 1,
                        end=cols[-1] + 1,
                        copies=list(group),
                        **extra,
                    )
                )
    return additions


def _cuts(nt, aa, samples, audit):
    """Reconsider pooled protection only when independent local comparisons agree."""
    blocks, _ = _scan_alignment(aa, nt, samples, refine=True)
    remove = set()
    for block in blocks:
        a, b = block["start"], block["end"]
        if block["status"] == "protected" and not block.get("original"):
            # Identity optimized by a protein aligner can be misleading. Look
            # for replicated evidence across disjoint pairs within subwindows.
            lo, hi = _refine_edges(aa, samples, a, b)
            if hi - lo + 1 >= 12 and _block(aa, samples, lo, hi)["status"] == "weak":
                tests = []
                for pos in sorted(set(range(lo, hi - 10, 12)) | {hi - 11}):
                    pairs = _close_support(aa, nt, samples, pos, pos + 11)
                    support = sum(
                        r["aa_excess"] >= 0.15 or r["nt_excess"] >= 0.12
                        for r in pairs.get("comparisons", [])
                    )
                    tests.append(
                        dict(
                            start=pos,
                            end=pos + 11,
                            pairs=pairs["pairs"],
                            support=support,
                        )
                    )
                block["tiles"] = tests
                # Protect on insufficient sampling or even one replicated tile.
                if all(t["pairs"] >= 3 and t["support"] < 2 for t in tests):
                    # Report identity for the actual preview span. Keep the
                    # pooled comparison on its original coordinate system.
                    prior = block.copy()
                    block.clear()
                    block.update(
                        _block(aa, samples, lo, hi),
                        original=prior,
                        tiles=tests,
                        reason="unreplicated_local_support",
                    )
        if block["status"] == "weak":
            remove.update(range(block["start"] - 1, block["end"]))
    if 4 * len(remove) > len(next(iter(aa.values()))):
        remove.clear()
        for block in blocks:
            if block["status"] == "weak":
                block.update(status="unassessed", reason="extensive_divergence")
    audit["blocks"] = blocks
    return remove


def _masks(nt, aa, samples, audit):
    """Mask a local outlier only where multiple other samples agree with each other."""
    counts = Counter(samples.values())
    names = sorted(n for n in aa if counts[samples[n]] == 1)
    masks = {}
    for n in names:
        # Rank peers across the full alignment, then verify support on both
        # sides of each window. Avoid multiple votes from one assembly.
        ranked = sorted(
            (-_identity(aa[n], aa[m], range(len(aa[n])), 30), m)
            for m in names
            if n != m
        )
        peers = [m for score, m in ranked[:5] if score <= -0.40]
        if len(peers) < 3:
            continue
        votes = Counter()
        evidence = []
        for start in range(0, len(aa[n]) - 11, 3):
            stop = start + 12
            cols = range(start, stop)
            if (
                any(aa[n][j] not in _AA for j in cols)
                or not set(nt[n][3 * start : 3 * stop]) <= _DNA
            ):
                continue
            tests = {m: _identity(aa[n], aa[m], cols, 10) for m in peers}
            if max(tests.values()) > 0.25:
                continue
            usable = [
                m for m in peers if tests[m] >= 0 and _anchored(aa, n, m, start, stop)
            ]
            if len(usable) < 3:
                continue
            # Require a mutually consistent neighborhood, rather than an
            # isolated nearest hit or a broadly divergent region.
            trio = next(
                (
                    t
                    for t in combinations(usable, 3)
                    if all(
                        _identity(aa[a], aa[b], cols, 10) >= 0.60
                        for a, b in combinations(t, 2)
                    )
                ),
                None,
            )
            if not trio:
                continue
            dna = []
            for m in usable:
                calls = [
                    a == b
                    for a, b in zip(
                        nt[n][3 * start : 3 * stop], nt[m][3 * start : 3 * stop]
                    )
                    if b in _DNA
                ]
                if len(calls) >= 30:
                    dna.append(sum(calls) / len(calls))
            if len(dna) != len(usable) or max(dna) > 0.45:
                continue
            evidence.append(
                dict(
                    start=start + 1,
                    end=stop,
                    peers=trio,
                    max_nt=max(dna),
                    max_aa=max(tests.values()),
                )
            )
            votes.update(cols)
        selected = {j for j, c in votes.items() if c >= 2}
        if selected and len(selected) * 4 <= sum(c in _AA for c in aa[n]):
            masks[n] = selected
            audit["masks"][n] = dict(
                intervals=[[s + 1, e + 1] for s, e in _runs(selected)], windows=evidence
            )
    return masks


def _preview(root, trials, winner, policy, limits, out):
    """Construct one opt-in comparison with an explicit, reversible coordinate map."""
    from twig.seqlab.adaptive_post import _measure
    from twig.seqlab.align_post import (
        write_fasta_from_dict,
        present_matrix,
        overlap_matrix,
    )

    mode = policy["homology_preview"]
    if mode not in MODES:
        raise TwigError(f"Unknown homology preview: {mode}")
    audit = dict(
        advisory=True,
        scope=mode,
        status="unassessed",
        initial=winner,
        blocks=[],
        insertions=[],
        masks={},
        coordinates="1-based inclusive primary codons. Insertions use skip-trimal coordinates and primary after.",
    )
    if trials[winner]["coverage"] != "eligible":
        return dict(audit, reason="ineligible_primary"), None
    nt, aa = _inputs(root, winner, trials)
    samples = {n: _sample_assembly(n, policy) for n in nt}
    paralog_ends = mode == "paralog-terminals"
    if len(set(samples.values())) < 4 or (len(nt) > 128 and not paralog_ends):
        return dict(audit, reason="outside_preview_size_range"), None
    if mode in TERMINAL_MODES:
        # Adaptive scoring may already prefer skip-trimal. Always use the
        # configured core for this comparison and keep the winner untouched.
        other = "configured" if winner == "skip-trimal" else "skip-trimal"
        if trials[other]["coverage"] != "eligible":
            return dict(audit, reason="ineligible_comparison"), None
        sources = {winner: (nt, aa), other: _inputs(root, other, trials)}
        compare = _terminals
        if paralog_ends:
            from twig.seqlab.paralog_terminals import _paralog_terminals

            compare = _paralog_terminals
            samples.update({n: _sample_assembly(n, policy) for n in sources[other][0]})
        candidate = compare(
            sources["configured"], sources["skip-trimal"], samples, audit
        )
        if candidate is None:
            if "reason" in audit:
                return audit, None
            return dict(
                audit,
                status="unchanged",
                reason="already_present"
                if audit.get("already_present")
                else "no_supported_extension",
            ), None
        result, peptides = candidate
    elif mode in codon_confidence.MODES:
        if len(nt) > 72:
            return dict(audit, reason="outside_codon_comparison_limit"), None
        mapping, masks = codon_confidence._placements(nt, aa, samples, mode, audit)
        # Review consumes the same one-based primary intervals for every
        # copy mask, including previews with copy-specific coordinate maps.
        audit["masks"] = {
            n: {"intervals": [[a + 1, b + 1] for a, b in _runs(cols)]}
            for n, cols in masks.items()
        }
        result = {}
        peptides = {}
        for name, row in mapping.items():
            masked = masks.get(name, set())
            result[name] = "".join(
                "---"
                if i is None
                else "NNN"
                if i in masked
                else nt[name][3 * i : 3 * i + 3]
                for i in row
            )
            peptides[name] = "".join(
                "-" if i is None else "X" if i in masked else aa[name][i] for i in row
            )
        audit["coordinates"] = (
            "1-based primary codons per copy, null denotes a gap. Mask positions use primary coordinates."
        )
    else:
        additions = {}
        if (
            mode
            in ("insertions", "combined", "paralog-insertions", "connected-insertions")
            and winner == "configured"
            and trials["skip-trimal"]["coverage"] == "eligible"
        ):
            expanded, proteins = _inputs(root, "skip-trimal", trials)
            additions = _insertions(
                nt,
                expanded,
                proteins,
                samples,
                audit,
                paralogs=mode in ("paralog-insertions", "connected-insertions"),
                connected=mode == "connected-insertions",
            )
        cuts = (
            _cuts(nt, aa, samples, audit)
            if mode in ("blocks", "combined", "paralog-blocks")
            else set()
        )
        if cuts and mode == "paralog-blocks":
            # The additional check can only veto a previously proposed block cut.
            _protect(aa, nt, samples, audit["blocks"])
            cuts = {
                j
                for b in audit["blocks"]
                if b["status"] == "weak"
                for j in range(b["start"] - 1, b["end"])
            }
        masks = _masks(nt, aa, samples, audit) if mode in ("copies", "combined") else {}
        if not (additions or cuts or masks):
            return dict(audit, status="unchanged"), None
        # Build every proposal in primary coordinates before introducing indels.
        # A whole-column omission takes precedence over a copy-specific mask.
        order = []
        for i in range(len(next(iter(aa.values())))):
            if i not in cuts:
                order.append(("primary", i))
            order.extend(("skip-trimal", j) for j in additions.get(i + 1, ()))
        result = {}
        peptides = {}
        for n in aa:
            bases = []
            residues = []
            for source, j in order:
                if source == "primary" and j in masks.get(n, ()):
                    bases.append("NNN")
                    residues.append("X")
                else:
                    seq, pep = (nt, aa) if source == "primary" else (expanded, proteins)
                    bases.append(seq[n][3 * j : 3 * j + 3])
                    residues.append(pep[n][j])
            result[n] = "".join(bases)
            peptides[n] = "".join(residues)
        audit["columns"] = [[s, j + 1] for s, j in order]
    _, present = present_matrix(result)
    # Bitsets keep the same all-pairs coverage test tractable for large
    # families without an integer matrix multiply over the full alignment.
    if paralog_ends and len(result) > 128:
        import numpy as np

        bits = [int.from_bytes(row, "big") for row in np.packbits(present, axis=1)]
        low_overlap = any(
            (a & b).bit_count() < limits.min_pair_overlap
            for a, b in combinations(bits, 2)
        )
    else:
        low_overlap = overlap_matrix(present).min() < limits.min_pair_overlap
    if (
        len(next(iter(result.values()))) < limits.min_retained_nt_length
        or not present.any(axis=1).all()
        or low_overlap
    ):
        return dict(audit, reason="preview_coverage"), None
    if result == nt:
        return dict(audit, status="unchanged"), None
    out.mkdir(parents=True, exist_ok=True)
    trial = dict(
        status="completed",
        coverage="eligible",
        score=None,
        stages={
            "final_export": _measure(result, {n.split("__")[0] for n in nt}, policy)
        },
    )
    for ext, rows in (("nt", result), ("aa", peptides)):
        path = out / f"filtered.{ext}.fa"
        write_fasta_from_dict(path, rows)
        trial[ext + "_sha256"] = digest_file(path)
    return dict(audit, status="advisory", preview="local"), trial
