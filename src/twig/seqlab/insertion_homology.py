"""Test cross-lineage homology of bounded insertions in a separate selection alignment."""

from collections import defaultdict
from itertools import combinations, product
from statistics import mean

from twig.locus.annotation import _TABLE, _unique_fasta
from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab.gap_placement import _MAX_GAP, _placement, _shift
from twig.seqlab.indel_realign import _realign, _project
from twig.seqlab.insertion_boundaries import _core, _overlaps, _resolve
from twig.seqlab.local_post import _MAX_CELLS, _MAX_COPIES, _runs
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file

_MIN_WIDTH = 4
_MAX_WIDTH = 24
_FLANK = 32
_MAX_CARRIERS = 32
_SENSE = frozenset(k for k, aa in _TABLE.items() if aa != "*")


def _identity(a, b, *, protein=False):
    """Ignore missing sites in flanks and weight each callable codon equally."""
    calls = [(x, y) for x, y in zip(a, b, strict=True) if x in _SENSE and y in _SENSE]
    if protein:
        return mean(_TABLE[x] == _TABLE[y] for x, y in calls)
    return mean(
        i == j for x, y in calls for i, j in zip(x, y, strict=True)
    ) if calls else 0, len(calls)


def _partition(flanks):
    """Infer two candidate groups from the flanks alone, rejecting ambiguous splits."""
    # Joining edges by decreasing identity gives two single-linkage components.
    # Demand separation on both sides before examining the inserted residues.
    components = {n: {n} for pair in flanks for n in pair}
    for (a, b), _ in sorted(flanks.items(), key=lambda p: -sum(p[1])):
        if components[a] is components[b]:
            continue
        merged = components[a] | components[b]
        for n in merged:
            components[n] = merged
        if len({id(c) for c in components.values()}) == 2:
            break
    groups = sorted({tuple(sorted(c)) for c in components.values()})
    if len(groups) != 2 or min(map(len, groups)) < 2:
        return None
    left, right = groups
    between = [flanks[tuple(sorted(k))] for k in product(left, right)]
    within = [[flanks[k] for k in combinations(group, 2)] for group in groups]
    for side in (0, 1):
        cross = mean(v[side] for v in between)
        if any(mean(v[side] for v in group) <= cross for group in within):
            return None
    # If one sequence fits both groups equally well, a split could just
    # reflect arbitrary ordering of ties in the similarity graph.
    highest = max(mean(pair) for pair in between)
    if any(min(map(mean, group)) < highest + 0.03 for group in within):
        return None
    return groups


def _assess(rows, samples, lo, hi, *, flank_bounds=None):
    """Evaluate one zero-based half-open interval without tree or truth labels."""
    copies = []
    for n, seq in rows.items():
        block = seq[lo:hi]
        if all(c == "---" for c in block):
            continue
        if not all(c in _SENSE for c in block):
            return dict(reason="partial_or_disrupted")
        copies.append(n)
    if not 4 <= len(copies) <= _MAX_CARRIERS:
        return dict(reason="carrier_count")
    if len({samples[n] for n in copies}) != len(copies):
        return dict(reason="repeated_carrier_assembly")
    left, right = flank_bounds or (lo, hi)
    flanks = {}
    for a, b in combinations(copies, 2):
        identity = []
        for window in (
            slice(max(0, left - _FLANK), left),
            slice(right, right + _FLANK),
        ):
            value, count = _identity(rows[a][window], rows[b][window])
            if count < 10:
                return dict(reason="short_flanks")
            identity.append(value)
        flanks[a, b] = identity
    groups = _partition(flanks)
    if not groups:
        return dict(reason="ambiguous_flanks")
    # Compare mean identities over pairs, not pooled residue counts. Local
    # protein conservation protects shared inserts even with synonymous drift.
    blocks = {n: rows[n][lo:hi] for n in copies}
    cross = list(product(*groups))
    within = [
        mean(
            _identity(blocks[a], blocks[b], protein=True)
            for a, b in combinations(group, 2)
        )
        for group in groups
    ]
    between = mean(_identity(blocks[a], blocks[b], protein=True) for a, b in cross)
    dna = mean(_identity(blocks[a], blocks[b])[0] for a, b in cross)
    background = mean(mean(flanks[tuple(sorted(pair))]) for pair in cross)
    info = dict(
        groups=groups,
        within_aa=within,
        cross_aa=between,
        cross_nt=dna,
        flank_nt=background,
    )
    if min(within) < 0.45:
        return dict(info, reason="weak_within_group")
    if between > 0.20 or dna > 0.50 or background - dna < 0.18:
        return dict(info, reason="insufficient_contrast")
    return dict(info, reason="lineage_contrast", split=True)


def _bounded(rows, samples, lo, hi, span):
    """Test the common interval first so trimming cannot manufacture a contrast."""
    first, last = span
    audit = dict(
        gap_start=lo + 1,
        gap_end=hi,
        start=first + 1,
        end=last,
        overlap=[first + 1, last],
    )
    if last - first < _MIN_WIDTH:
        return dict(audit, reason="short_overlap")
    # Always infer group membership outside the original gap. Otherwise
    # trimmed positions could help choose the partition that justifies them.
    result = _assess(rows, samples, first, last, flank_bounds=(lo, hi))
    if not result.get("split"):
        return dict(audit, **result)
    core, scores = _core(rows, result["groups"], first, last, _TABLE)
    audit["scores"] = scores
    if core is None or core[1] - core[0] < _MIN_WIDTH:
        result.pop("split")
        result["reason"] = "uncertain_boundary"
    elif core != span:
        audit.update(start=core[0] + 1, end=core[1])
        result = _assess(rows, samples, *core, flank_bounds=(lo, hi))
    return dict(audit, **result)


def _proposals(rows, samples, lo, hi, *, boundaries, discontinuous):
    """Keep legacy checks intact and never combine evidence across a gap."""
    if not (boundaries or discontinuous):
        yield dict(start=lo + 1, end=hi, **_assess(rows, samples, lo, hi))
        return
    spans, reason = _overlaps(rows, lo, hi, _SENSE)
    if not spans or (len(spans) != 1 and not discontinuous):
        if not reason:
            reason = "no_common_overlap" if discontinuous else "discontinuous_overlap"
        yield dict(gap_start=lo + 1, gap_end=hi, start=lo + 1, end=hi, reason=reason)
        return
    # Every run independently passes the width, contrast and boundary tests.
    # The fixed outer bounds keep sister runs out of the grouping evidence.
    for i, span in enumerate(spans, 1):
        item = _bounded(rows, samples, lo, hi, span)
        if discontinuous:
            item.update(piece=i, pieces=len(spans))
        yield item


def _screen(
    rows,
    samples,
    *,
    boundaries=False,
    discontinuous=False,
    shift=False,
    realign=False,
    guarded=False,
    scan=False,
):
    """Find internal gaps with matching boundaries supported by multiple samples."""
    expansion = realign or guarded or scan
    if sum((realign, guarded, scan)) > 1 or (
        expansion and (shift or boundaries or discontinuous)
    ):
        raise TwigError("Local realignment requires a separate comparison")
    if shift and (boundaries or discontinuous):
        raise TwigError("Gap shifts and insertion splits are separate comparisons")
    minimum, maximum = (1, _MAX_GAP) if shift else (_MIN_WIDTH, _MAX_WIDTH)
    widths = {len(s) for s in rows.values()}
    if (
        len(widths) != 1
        or 0 in widths
        or next(iter(widths)) % 3
        or rows.keys() != samples.keys()
    ):
        raise TwigError(
            "Expected a rectangular codon alignment and one assembly per copy"
        )
    width = widths.pop() // 3
    audit = dict(status="unchanged", columns=width, output_columns=width, intervals=[])
    if len(rows) > _MAX_COPIES or len(rows) * width > _MAX_CELLS:
        return dict(audit, status="unassessed", reason="size_limit")
    codons = {}
    witnesses = defaultdict(set)
    for n, s in sorted(rows.items()):
        seq = [s[i : i + 3].upper() for i in range(0, len(s), 3)]
        codons[n] = seq
        if expansion:
            continue
        for start, end in _runs(i for i, c in enumerate(seq) if c == "---"):
            lo, hi = start - 1, end
            if not (minimum <= hi - lo <= maximum and lo and hi < width):
                continue
            if seq[lo - 1] in _SENSE and seq[hi] in _SENSE:
                witnesses[lo, hi].add(samples[n])
    if expansion:
        return _realign(codons, samples, audit, protect=guarded, scan=scan)
    for (lo, hi), absent in sorted(witnesses.items()):
        if len(absent) < 2:
            continue
        if shift:
            audit["intervals"].append(_placement(codons, samples, lo, hi))
            continue
        for item in _proposals(
            codons, samples, lo, hi, boundaries=boundaries, discontinuous=discontinuous
        ):
            item["absent_samples"] = sorted(absent)
            audit["intervals"].append(item)
    if shift:
        _resolve(audit["intervals"], action="shift")
        if any(item.get("shift") for item in audit["intervals"]):
            audit["status"] = "shifted"
        return audit
    if boundaries or discontinuous:
        _resolve(audit["intervals"])
    extra = 0
    for item in audit["intervals"]:
        if item.get("split"):
            lo, hi = item["start"] - 1, item["end"]
            k = hi - lo
            item["output_intervals"] = [
                [lo + extra + 1, hi + extra],
                [lo + extra + 1 + k, hi + extra + k],
            ]
            extra += k
    audit["output_columns"] += extra
    if extra:
        audit["status"] = "separated"
    return audit


def _expand(sequence, name, audit, unit):
    """Separate paired blocks into adjacent columns, preserving each residue exactly once."""
    pieces = []
    offset = 0
    for block in audit["intervals"]:
        if not block.get("split"):
            continue
        start = (block["start"] - 1) * unit
        end = block["end"] * unit
        pieces.append(sequence[offset:start])
        for group in block["groups"]:
            pieces.append(sequence[start:end] if name in group else "-" * (end - start))
        offset = end
    pieces.append(sequence[offset:])
    expanded = "".join(pieces)
    if (
        expanded.replace("-", "") != sequence.replace("-", "")
        or len(expanded) != unit * audit["output_columns"]
    ):
        raise TwigError(
            "Insertion check changed sequence content or alignment dimensions"
        )
    return expanded


def _write_insertions(post, policy, *, masked=False):
    """Rearrange a separate selection pair using fixed unmasked evidence."""
    primary = post.with_suffix(".nt.fa")
    source = post.parent / "selection" if masked else post
    paths = {k: source.with_suffix(f".{k}.fa") for k in ("nt", "aa")}
    records = {k: list(_unique_fasta(p)) for k, p in paths.items()}
    nt = {h.split()[0]: s for h, s in _unique_fasta(primary)}
    samples = {n: _sample_assembly(n, policy) for n in nt}
    boundaries = policy.get("boundaries", False)
    discontinuous = policy.get("discontinuous", False)
    shift = policy.get("shift", False)
    expansion = {k: policy.get(k, False) for k in ("realign", "guarded", "scan")}
    audit = _screen(
        nt,
        samples,
        boundaries=boundaries,
        discontinuous=discontinuous,
        shift=shift,
        **expansion,
    )
    transform = _expand
    method = "insertion-boundaries-v1" if boundaries else "insertion-homology-v1"
    if any(expansion.values()):
        mode = next(k for k, v in expansion.items() if v)
        method, transform = f"insertion-{mode}-v1", _project
    elif shift:
        method, transform = "insertion-shift-v1", _shift
    audit.update(
        method="insertion-discontinuous-v1" if discontinuous else method,
        coordinates="1-based inclusive codons",
        source=source.name,
        samples=samples,
        primary_sha256=digest_file(primary),
        source_sha256={k: digest_file(p) for k, p in paths.items()},
        output_sha256={},
    )
    products = {}
    for kind, unit in (("nt", 3), ("aa", 1)):
        if {h.split()[0] for h, _ in records[kind]} != nt.keys():
            raise TwigError("Insertion check requires matching NT and AA identifiers")
        lines = []
        for header, s in records[kind]:
            name = header.split()[0]
            if len(s) != unit * audit["columns"]:
                raise TwigError("Insertion check requires matching NT and AA lengths")
            lines.append(f">{header}\n{transform(s,name,audit,unit)}\n")
        products[kind] = "".join(lines)
    for kind, text in products.items():
        path = post.parent / f"selection.insertions.{kind}.fa"
        with path.open("x") as out:
            out.write(text)
        audit["output_sha256"][kind] = digest_file(path)
    _atomic_json(post.parent / "selection.insertions.json", audit)
    return audit
