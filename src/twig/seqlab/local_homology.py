"""Check local homology in recovered intervals or across a complete alignment."""

from collections import Counter, defaultdict
from itertools import groupby

from twig.locus.annotation import _unique_fasta
from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab.frame_table import _projection
from twig.utils import TwigError

_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
_MIN_COLUMNS = 12
_MIN_EXCESS = 0.05


def _read(path):
    rows = {n.split()[0]: s.upper() for n, s in _unique_fasta(path)}
    if len(set(map(len, rows.values()))) != 1:
        raise TwigError(f"Invalid local homology alignment: {path}")
    return rows


def _columns(rows, names):
    return [
        (i // 3 + 1, "".join(rows[n][i : i + 3] for n in names))
        for i in range(0, len(rows[names[0]]), 3)
    ]


def _identity(distributions):
    """Average pairwise match probability, giving each assembly one vote."""
    # Accumulate against earlier samples so a large expansion cannot dominate
    # and calculating an average does not need a quadratic distance matrix.
    total = Counter()
    matches = 0.0
    for counts in distributions:
        size = sum(counts.values())
        for aa, count in counts.items():
            fraction = count / size
            matches += total[aa] * fraction
            total[aa] += fraction
    n = len(distributions)
    return matches / (n * (n - 1) / 2)


def _block(rows, samples, start, end):
    """Contrast aligned identity with the block's assembly-specific composition."""
    background = defaultdict(Counter)
    observations = []
    for col in range(start - 1, end):
        by_assembly = defaultdict(Counter)
        for n, seq in rows.items():
            if seq[col] in _AA:
                by_assembly[samples[n]][seq[col]] += 1
        if len(by_assembly) < 3:
            continue
        observations.append((_identity(by_assembly.values()), tuple(by_assembly)))
        for t, counts in by_assembly.items():
            # Average copy frequencies within each observed assembly-column
            # before pooling. The null keeps the actual column's samples.
            size = sum(counts.values())
            background[t].update({a: k / size for a, k in counts.items()})
    record = dict(
        start=start,
        end=end,
        assessable_columns=len(observations),
        samples=len(background),
        status="unassessed",
    )
    if len(observations) < _MIN_COLUMNS:
        return record
    observed = sum(v for v, _ in observations) / len(observations)
    expected = sum(
        _identity([background[t] for t in names]) for _, names in observations
    ) / len(observations)
    record.update(
        identity=observed,
        background=expected,
        excess=observed - expected,
        status="weak" if observed - expected < _MIN_EXCESS else "supported",
    )
    # Near-invariant composition provides too little room to outperform the
    # background, even for a perfectly conserved block.
    if expected >= 1 - _MIN_EXCESS:
        record.update(status="unassessed", reason="low_complexity")
    return record


def _project_mask(mask, source, export):
    """Map final coordinates back across columns dropped by MACSE on export."""
    before, after = _read(source), _read(export)
    names = sorted(after)
    if not after.keys() <= before.keys():
        raise TwigError("Missing rows in local block projection")
    mapping = _projection(_columns(before, names), _columns(after, names))
    wanted = {c for a, b in mask["intervals"] for c in range(a, b + 1)}
    keep = sorted(i for i, (j, _) in mapping.items() if j in wanted)
    if len(keep) != len(wanted):
        raise TwigError("Ambiguous local block projection")
    # Do not remove interleaved columns that may still carry other copies.
    intervals = []
    for k in keep:
        if intervals and intervals[-1][1] + 1 == k:
            intervals[-1][1] = k
        else:
            intervals.append([k, k])
    mask.update(width=len(before[names[0]]), intervals=intervals)


def _masked_rows(rows, mask, checksum):
    """Bind interval edits to the same pre-overlap alignment."""
    width = mask["width"]
    if (
        mask["sha256"] != checksum
        or width % 3
        or {len(seq) for seq in rows.values()} != {width}
    ):
        raise TwigError(
            "Local block coordinates do not match the edge alignment or trimAl output"
        )
    # Use contiguous nucleotide slices to preserve every other codon, including
    # internal stop and frameshift markers needed by the final export.
    keep = []
    cursor = 0
    for first, last in mask["intervals"]:
        start, stop = 3 * (first - 1), 3 * last
        if not cursor <= start < stop <= width:
            raise TwigError("Invalid recovered block interval")
        keep.append(slice(cursor, start))
        cursor = stop
    keep.append(slice(cursor, width))
    if not any(part.start < part.stop for part in keep):
        raise TwigError("Recovered block mask removes the entire alignment")
    # Rechecking overlap after a cut can change the greedy row deletion
    # order. Do not readmit any copies excluded in the original winner.
    tokens = {n.split()[0] for n in rows}
    names = set(mask.get("retained", tokens))
    if not names or not names <= tokens:
        raise TwigError("Changed copy set in local block check")
    return {
        n: "".join(seq[part] for part in keep)
        for n, seq in rows.items()
        if n.split()[0] in names
    }


def _check_blocks(folder, policy, trials, winner):
    """Veto a skip-trimAl choice only with evidence and an eligible alternative."""
    result = dict(
        initial=winner,
        status="not_applicable",
        blocks=[],
        minimum_columns=_MIN_COLUMNS,
        minimum_excess=_MIN_EXCESS,
        coordinates="1-based inclusive skip-trimal codons",
    )
    if winner != "skip-trimal" or trials[winner]["coverage"] != "eligible":
        return winner, result
    if trials["configured"]["coverage"] != "eligible":
        result.update(status="unassessed", reason="configured_ineligible")
        return winner, result

    configured = _read(folder / "configured/filtered.nt.fa")
    expanded = _read(folder / "skip-trimal/filtered.nt.fa")
    aa = _read(folder / "skip-trimal/filtered.aa.fa")
    if set(aa) != set(expanded) or any(len(expanded[n]) != 3 * len(aa[n]) for n in aa):
        raise TwigError("Mismatched NT and AA rows in local homology check")
    shared = sorted(configured.keys() & expanded.keys())
    if not shared:
        result.update(status="unassessed", reason="no_shared_copies")
        return winner, result
    # Work on shared copies only. Repeated or masked columns can be ambiguous.
    # Never call those columns newly recovered on incomplete projections.
    original = _columns(configured, shared)
    mapping = _projection(_columns(expanded, shared), original)
    if len(mapping) != len(original):
        result.update(status="unassessed", reason="ambiguous_column_map")
        return winner, result
    samples = {name: _sample_assembly(name, policy) for name in aa}
    length = len(next(iter(aa.values())))
    for added, indices in groupby(range(1, length + 1), key=lambda i: i not in mapping):
        if added:
            columns = list(indices)
            result["blocks"].append(_block(aa, samples, columns[0], columns[-1]))
    statuses = {r["status"] for r in result["blocks"]}
    if "weak" in statuses:
        result["status"] = "veto"
        return "configured", result
    result["status"] = "supported" if "supported" in statuses else "unassessed"
    if result["status"] == "unassessed":
        result["reason"] = "no_informative_blocks"
    return winner, result


_WINDOW_STEP = 3
_MIN_FLANK = 30
_MIN_PAIRS = 3
_DNA = frozenset("ACGT")


def _paired_excess(pairs):
    """Center identity on expected matches under independent column shuffling."""
    if not pairs:
        return None
    left, right = zip(*pairs)
    counts = Counter(right)
    chance = (
        sum(count * counts[base] for base, count in Counter(left).items())
        / len(pairs) ** 2
    )
    return sum(a == b for a, b in pairs) / len(pairs) - chance


def _close_support(aa, nt, samples, start, end):
    """Test for retained local signal between samples paired by independent flanks."""
    # Only use single-copy samples here. Choosing the closest paralog within the
    # suspect region would bias the test toward finding a local match.
    sizes = Counter(samples.values())
    names = sorted(n for n, t in samples.items() if sizes[t] == 1)
    if len(names) < 2 * _MIN_PAIRS or len(names) > 128:
        return dict(
            pairs=0,
            reason="insufficient_single_copy_samples"
            if len(names) < 2 * _MIN_PAIRS
            else "pair_limit",
        )
    left, right = start - 1, end
    flank = {
        n: aa[n][max(0, left - 96) : left] + aa[n][right : right + 96] for n in names
    }
    candidates = []
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            valid = [
                x == y for x, y in zip(flank[a], flank[b]) if x in _AA and y in _AA
            ]
            if len(valid) >= _MIN_FLANK and 2 * sum(valid) >= len(valid):
                candidates.append((-sum(valid) / len(valid), -len(valid), a, b))
    used = set()
    pairs = []
    for _, _, a, b in sorted(candidates):
        if a in used or b in used:
            continue
        cols = [
            j
            for j in range(left, right)
            if aa[a][j] in _AA
            and aa[b][j] in _AA
            and set(nt[a][j * 3 : j * 3 + 3] + nt[b][j * 3 : j * 3 + 3]) <= _DNA
        ]
        if len(cols) < _MIN_COLUMNS:
            continue
        # Preserve codon position in the null, including third-base bias.
        aa_delta = _paired_excess([(aa[a][j], aa[b][j]) for j in cols])
        dna_delta = (
            sum(
                _paired_excess([(nt[a][j * 3 + k], nt[b][j * 3 + k]) for j in cols])
                for k in range(3)
            )
            / 3
        )
        pairs.append(
            dict(ids=[a, b], columns=len(cols), aa_excess=aa_delta, nt_excess=dna_delta)
        )
        used.update((a, b))
    if len(pairs) < _MIN_PAIRS:
        return dict(
            pairs=len(pairs), reason="insufficient_flank_pairs", comparisons=pairs
        )
    return dict(
        pairs=len(pairs),
        comparisons=pairs,
        **{
            key: sum(p[key] for p in pairs) / len(pairs)
            for key in ("aa_excess", "nt_excess")
        },
    )


def _refine_edges(aa, samples, start, end):
    """Move only inward until two adjacent sites lack strong assembly agreement."""

    def weak(col):
        by_assembly = defaultdict(Counter)
        for name, row in aa.items():
            letter = row[col - 1]
            if letter in _AA:
                by_assembly[samples[name]][letter] += 1
        return len(by_assembly) >= 3 and _identity(by_assembly.values()) < 0.20

    # A sliding window can straddle a conserved flank. Avoid extending
    # the proposed cut across it or chasing internal isolated matches.
    def inward(pos, step):
        for delta in range(_WINDOW_STEP + 1):
            col = pos + step * delta
            if weak(col) and weak(col + step):
                return col
        return pos + step * (_WINDOW_STEP + 1)

    return inward(start, 1), inward(end, -1)


def _protect_block(b, aa, nt, samples):
    start, end = b["start"], b["end"]
    evidence = b["flank_pairs"] = _close_support(aa, nt, samples, start, end)
    if evidence["pairs"] < _MIN_PAIRS:
        b.update(status="unassessed", reason=evidence["reason"])
    elif max(evidence["aa_excess"], evidence["nt_excess"]) >= _MIN_EXCESS:
        b.update(status="protected", reason="close_pair_signal")


def _scan_alignment(aa, nt, samples, *, refine=False):
    """Screen every window, then check the union of weak spans for divergence."""
    size = len(next(iter(aa.values())))
    last = size - _MIN_COLUMNS + 1
    spans = []
    counts = Counter()
    # Include the final offset even when it falls between stride positions.
    for start in sorted(
        set(range(1, last + 1, _WINDOW_STEP)) | ({last} if last >= 1 else set())
    ):
        end = start + _MIN_COLUMNS - 1
        window = _block(aa, samples, start, end)
        counts[window["status"]] += 1
        if window["status"] != "weak":
            continue
        if spans and start <= spans[-1][1] + 1:
            spans[-1][1] = end
        else:
            spans.append([start, end])
    blocks = []
    for start, end in spans:
        b = _block(aa, samples, start, end)
        blocks.append(b)
        if b["status"] != "weak":
            continue
        _protect_block(b, aa, nt, samples)
    if (
        sum(b["end"] - b["start"] + 1 for b in blocks if b["status"] == "weak")
        > size / 4
    ):
        for b in blocks:
            if b["status"] == "weak":
                b.update(status="unassessed", reason="extensive_divergence")
    if refine:
        # Never convert a protected or unassessed span to a new cut by
        # changing its boundaries. Keep both sets of scores for audit.
        for b in blocks:
            if b["status"] != "weak":
                continue
            start, end = b["start"], b["end"]
            first, last = _refine_edges(aa, samples, start, end)
            if last - first + 1 < _MIN_COLUMNS:
                b.update(status="unassessed", reason="short_after_refinement")
                continue
            if (first, last) != (start, end):
                prior = b.copy()
                b.clear()
                b.update(_block(aa, samples, first, last), original=prior)
                if b["status"] == "weak":
                    _protect_block(b, aa, nt, samples)
    return blocks, dict(counts)


def _check_alignment(folder, policy, trials, winner):
    """Check the entire eligible winner without using the other candidate's coordinates."""
    result = dict(
        initial=winner,
        scope="alignment",
        status="not_applicable",
        blocks=[],
        window=_MIN_COLUMNS,
        stride=_WINDOW_STEP,
        minimum_excess=_MIN_EXCESS,
        coordinates=f"1-based inclusive {winner} codons",
    )
    if trials[winner]["coverage"] != "eligible":
        return winner, result
    aa = _read(folder / winner / "filtered.aa.fa")
    nt = _read(folder / winner / "filtered.nt.fa")
    if aa.keys() != nt.keys() or any(len(nt[n]) != len(s) * 3 for n, s in aa.items()):
        raise TwigError("Mismatched NT and AA rows in local homology check")
    samples = {n: _sample_assembly(n, policy) for n in aa}
    advisory = policy.get("review_alignment_blocks", False)
    blocks, counts = _scan_alignment(aa, nt, samples, refine=advisory)
    if advisory:
        result.update(advisory=True, edge_identity=0.20)
        for b in blocks:
            if b["status"] == "weak":
                b["reason"] = "divergent_or_unrelated"
    result.update(blocks=blocks, windows=counts)
    labels = {b["status"] for b in blocks}
    if "weak" in labels:
        result["status"] = "veto"
    elif "unassessed" in labels or not counts.get("supported"):
        result["status"] = "unassessed"
    elif "protected" in labels:
        result["status"] = "protected"
    else:
        result["status"] = "supported"
    return winner, result
