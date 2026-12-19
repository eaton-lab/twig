"""Experimental local codon refinement before post-filtering."""

import csv
import json
from functools import lru_cache
from itertools import pairwise
from math import comb

from loguru import logger

from twig.locus.annotation import _TABLE, _unique_fasta
from twig.seqlab.alignment_identity import _sample_assembly
from twig.seqlab.codon_confidence import _comparisons, _propose
from twig.seqlab.indel_realign import (
    _MAX_TIPS,
    _MAX_WORK,
    _SENSE,
    _agreement,
    _anchors,
    _guide,
    _project,
)
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_FIELDS = (
    "start",
    "end",
    "context",
    "reason",
    "favor",
    "oppose",
    "gain",
    "strict_gain",
    "added",
    "output_start",
    "output_end",
)


@lru_cache(maxsize=4096)
def _evidence(a, b):
    # Synonymous conservation helps localize indels. Allow a single-base
    # change cheaply so a nonsynonymous substitution alone cannot open a gap.
    if _TABLE[a] == _TABLE[b]:
        return 5 if a == b else 3
    return (-0.5, -2.5, -4)[sum(x != y for x, y in zip(a, b, strict=True)) - 1]


def _window(rows, samples, lo, hi):
    """Compare a flank-guided proposal against two pairwise gap costs."""
    active = {}
    for name, s in rows.items():
        if all(c == "---" for c in s[lo - 1 : hi + 1]):
            continue
        if s[lo - 1] not in _SENSE or s[hi] not in _SENSE:
            return dict(reason="partial_edge")
        if any(c != "---" and c not in _SENSE for c in s[lo:hi]):
            return dict(reason="disrupted")
        active[name] = [i if s[i] != "---" else None for i in range(lo, hi)]
    pieces = {n: [i for i in row if i is not None] for n, row in active.items()}
    if not any(pieces.values()):
        return dict(reason="empty_window")
    gaps = any(None in row for row in active.values())
    audit = dict(context="gapped" if gaps else "ungapped")
    if not gaps and hi - lo < 3:
        return dict(audit, reason="short_ungapped")
    guide = _guide(rows, sorted(active), lo, hi)
    if not guide:
        return dict(audit, reason="short_flanks")
    # Build profiles without consulting the reference coordinate map. A gap
    # direction switch can separate two unrelated lineage-specific inserts.
    opts = dict(
        score=_evidence, adjacent=True, opening=3.5, extension=0.35, switch=1.75
    )
    proposal = _propose(pieces, rows, guide, **opts)
    if active == proposal:
        return dict(audit, reason="stable")
    size = len(next(iter(proposal.values())))
    if size > hi - lo + 16:
        return dict(audit, reason="large_expansion")
    votes = _agreement(active, proposal, _comparisons(pieces, rows, **opts), samples)
    audit.update(votes)
    if votes["gain"] <= 0 or votes["favor"] < max(3, 2 * votes["oppose"]):
        return dict(audit, reason="low_pair_support")
    # Check against more conservative, pairwise paths. Ties do not count
    # as independent agreement. Copy-rich samples have one averaged vote.
    opts.update(opening=5, extension=0.6, switch=2.5)
    strict = _agreement(active, proposal, _comparisons(pieces, rows, **opts), samples)
    audit["strict_gain"] = strict["gain"]
    if strict["gain"] <= 0 or strict["favor"] <= strict["oppose"]:
        return dict(audit, reason="gap_cost_sensitive")
    # A private split of an otherwise continuous row is especially risky
    # for selection analyses. Require replication for novel isolated blocks.
    original_sets = {
        frozenset(n for n, r in active.items() if r[j] is not None)
        for j in range(hi - lo)
    }
    for j in range(size):
        carriers = frozenset(n for n, r in proposal.items() if r[j] is not None)
        if carriers not in original_sets and len({samples[n] for n in carriers}) < 2:
            return dict(audit, reason="private_split")
    mapping = {
        n: [None if x is None else x + 1 for x in proposal.get(n, [None] * size)]
        for n in rows
    }
    return dict(
        audit,
        reason="supported",
        added=size - (hi - lo),
        realigned=True,
        source_columns=mapping,
    )


def _audit(sequences, samples):
    """Measure every interval in the source coordinates, without cascading edits."""
    lengths = {len(s) for s in sequences.values()}
    if (
        len(lengths) != 1
        or 0 in lengths
        or next(iter(lengths)) % 3
        or sequences.keys() != samples.keys()
        or not all(samples.values())
    ):
        raise TwigError(
            "Expected a nonempty rectangular codon alignment with a assembly for each copy"
        )
    width = lengths.pop() // 3
    audit = dict(
        method="codon-boundary-v1",
        status="unchanged",
        columns=width,
        output_columns=width,
        intervals=[],
        coordinates="1-based inclusive codons",
    )
    if len(sequences) > _MAX_TIPS or width * len(sequences) > 200000:
        return dict(audit, status="unassessed", reason="size_limit")
    rows = {
        n: [s[i : i + 3].upper() for i in range(0, len(s), 3)]
        for n, s in sorted(sequences.items())
    }
    anchors = list(_anchors(rows, samples))
    audit["anchors"] = [i + 1 for i in anchors]
    if len(anchors) < 2:
        return dict(audit, status="unassessed", reason="insufficient_anchors")
    work = 0
    for left, right in pairwise(anchors):
        lo, hi = left + 1, right
        if lo >= hi:
            continue
        item = dict(start=lo + 1, end=hi)
        audit["intervals"].append(item)
        if hi - lo > 48:
            item.update(reason="wide_window")
            continue
        work += comb(len(rows), 2) * (hi - lo + 1) ** 2
        if work > _MAX_WORK:
            return dict(
                audit,
                status="unassessed",
                reason="work_limit",
                intervals=[],
                output_columns=width,
            )
        item.update(_window(rows, samples, lo, hi))
        if item.get("realigned"):
            item["output_start"] = lo + 1 + audit["output_columns"] - width
            audit["output_columns"] += item["added"]
            item["output_end"] = hi + audit["output_columns"] - width
            audit["status"] = "realigned"
    return audit


def run_align_refine(args):
    """Write the audit and optionally a separate realigned FASTA.

    Args
    ----
    args : argparse.Namespace
        Input FASTA path, new output directory and realign switch.

    Returns
    -------
    dict
        Advisory source coordinates, comparisons and proposed column maps.

    Raises
    ------
    TwigError
        If IDs or dimensions are invalid, a path is occupied, or a change
        cannot be projected without losing original residues.
    OSError
        If a file cannot be read or written.
    """
    before = digest_file(args.input)
    records = list(_unique_fasta(args.input))
    nt = {h.split()[0]: s for h, s in records}
    audit = _audit(nt, {n: _sample_assembly(n, {}) for n in nt})
    revised = {n: _project(s, n, audit, 3) for n, s in nt.items()}
    if digest_file(args.input) != before:
        raise TwigError("Input alignment changed during audit")
    try:
        args.out.mkdir(parents=True, exist_ok=False)
    except FileExistsError as exc:
        raise TwigError(f"Choose a new output directory: {args.out}") from exc
    audit.update(input_sha256=before, exported=bool(args.realign))
    with (args.out / "intervals.tsv").open("x", newline="") as handle:
        writer = csv.DictWriter(
            handle, _FIELDS, delimiter="\t", extrasaction="ignore", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(audit["intervals"])
    if args.realign:
        out = args.out / "refined.nt.fa"
        with out.open("x") as handle:
            for header, _ in records:
                handle.write(f">{header}\n{revised[header.split()[0]]}\n")
        audit["output_sha256"] = digest_file(out)
    (args.out / "audit.json").write_text(json.dumps(audit, sort_keys=True) + "\n")
    total = sum(bool(i.get("realigned")) for i in audit["intervals"])
    logger.info(
        "Boundary review | {} | {} proposed windows | {} codons to {} | {}",
        audit.get("reason", audit["status"]),
        total,
        audit["columns"],
        audit["output_columns"],
        args.out,
    )
    return audit
