"""Advisory terminal recovery anchored by reciprocal cross-assembly copy matches."""

from collections import defaultdict
from math import ceil

import numpy as np

from twig.seqlab.frame_table import _projection
from twig.seqlab.local_homology import _columns
from twig.seqlab.terminal_support import _MIN_WINDOW, _assemble, _walk, _window

_MAX_ROWS = 1024
_MAX_CELLS = 4_000_000
_MAX_WIDTH = 30_000
_MIN_SAMPLES = 4
_ANCHOR = 32


def _cohorts(rows, samples):
    """Find conservative cliques without using residues from the proposed edit."""
    names = sorted(rows)
    width = len(rows[names[0]])
    values = np.frombuffer(
        "".join(rows[n] for n in names).encode("ascii"), dtype=np.uint8
    ).reshape(len(names), width)
    by_assembly = defaultdict(list)
    for i, n in enumerate(names):
        by_assembly[samples[n]].append(i)

    # Count identical callable residues over a fixed window. Never give a
    # short match the same weight as a complete one. Compare every rival
    # within each assembly before testing reciprocal best matches.
    scores = np.empty((len(names), len(names)), dtype=np.int16)
    for i, row in enumerate(values):
        scores[i] = ((values == row) & (row != ord("-"))).sum(axis=1)
    top = np.zeros_like(scores, dtype=bool)
    for indices in by_assembly.values():
        block = scores[:, indices]
        best = block.argmax(axis=1)
        maximum = block.max(axis=1)
        confident = maximum >= ceil(width * 0.65)
        if len(indices) > 1:
            confident &= maximum - np.partition(block, -2, axis=1)[:, -2] >= 2
        confident[indices] = False
        top[np.flatnonzero(confident), np.asarray(indices)[best[confident]]] = True

    # Identical closed neighborhoods imply a clique. A bridging paralog
    # cannot connect two mutually inconsistent groups by transitivity.
    adjacent = top & top.T
    np.fill_diagonal(adjacent, True)
    groups = defaultdict(list)
    for name, signature in zip(names, np.packbits(adjacent, axis=1), strict=True):
        groups[signature.tobytes()].append(name)
    return [g for g in groups.values() if len(g) >= _MIN_SAMPLES]


def _assess_end(core, expanded, samples, side, positions, record):
    """Choose at most one supported cohort per boundary, abstaining on conflict."""
    if len(positions) < _MIN_WINDOW:
        record["reason"] = "too_short" if positions else "no_loss"
        return {}
    width = len(next(iter(core[1].values())))
    if width < _MIN_WINDOW:
        record["reason"] = "short_anchor"
        return {}
    anchor = range(width)[:_ANCHOR] if side == "left" else range(width)[-_ANCHOR:]
    record["anchor_columns"] = [anchor[0] + 1, anchor[-1] + 1]
    groups = _cohorts(_window(*core, anchor, samples), samples)
    record["cohorts"] = []
    proposals = []
    for group in groups:
        # A column occupied exclusively by another lineage is a gap in
        # this one. A mask, stop or uncallable codon is never such a gap.
        cols = [
            j
            for j in positions
            if any(
                expanded[0][n][3 * j : 3 * j + 3] != "---" or expanded[1][n][j] != "-"
                for n in group
            )
        ]
        evidence = dict(copies=group, windows=[], occupied=len(cols))
        accepted = _walk(
            core,
            expanded,
            {n: samples[n] for n in group},
            side,
            cols,
            evidence,
            min_samples=_MIN_SAMPLES,
        )
        # Window bounds can include insertions present only in other
        # lineages. Record exact source columns even when adaptive wins.
        evidence["supported"] = len(accepted)
        evidence["supported_columns"] = [j + 1 for j in sorted(accepted)]
        record["cohorts"].append(evidence)
        if accepted:
            proposals.append(accepted)
    if len(proposals) == 1:
        record["reason"] = "supported"
        return proposals[0]
    if proposals:
        record["reason"] = "competing_cohorts"
    else:
        record["reason"] = "unsupported_extension" if groups else "no_reciprocal_cohort"
    return {}


def _paralog_terminals(core, expanded, samples, audit):
    """Project boundaries on shared tips and preserve every primary sequence."""
    nt, aa = core
    raw, proteins = expanded
    width = len(next(iter(aa.values())))
    full = len(next(iter(proteins.values())))
    shared = sorted(nt.keys() & raw.keys())
    audit["roster"] = dict(
        shared=len(shared),
        configured_only=sorted(nt.keys() - raw.keys()),
        comparison_only=sorted(raw.keys() - nt.keys()),
    )
    if (
        max(len(nt), len(raw)) > _MAX_ROWS
        or max(width, full) > _MAX_WIDTH
        or width * len(nt) + full * len(raw) > _MAX_CELLS
    ):
        audit["reason"] = "terminal_resource_limit"
        return None
    # Losing a rival in either export could manufacture a best hit. Use
    # shared rows for coordinate checks, but only complete samples as voters.
    excluded = {samples[n] for n in nt.keys() ^ raw.keys()}
    voters = {n: samples[n] for n in shared if samples[n] not in excluded}
    audit["roster"].update(
        excluded_samples=sorted(excluded), voting_samples=len(set(voters.values()))
    )
    if len(set(voters.values())) < _MIN_SAMPLES:
        audit["reason"] = "insufficient_complete_samples"
        return None
    mapping = _projection(_columns(raw, shared), _columns(nt, shared))
    # An ambiguous internal repeat does not prevent us from locating a
    # unique boundary. Never use the nearest interior match as the edge.
    coords = {dest: src for src, (dest, _) in mapping.items()}
    audit["coordinates"] = (
        "1-based codons. Anchors use configured positions. Extension windows and masks use skip-trimal."
    )
    audit["unique_core_columns"] = len(mapping)
    audit["assessable_boundaries"] = sum(edge in coords for edge in (1, width))
    ends = audit["terminals"] = {}
    extra = {}
    for side, edge in (("left", 1), ("right", width)):
        record = ends[side] = dict(
            boundary=coords.get(edge), omitted=None, restored=0, windows=[]
        )
        extra[side] = {}
        if edge not in coords:
            record["reason"] = "ambiguous_boundary"
            continue
        positions = (
            range(coords[edge] - 2, -1, -1)
            if side == "left"
            else range(coords[edge], full)
        )
        record["omitted"] = len(positions)
        extra[side] = _assess_end(core, expanded, voters, side, positions, record)
        record["restored"] = len(extra[side])
    extensions = extra["left"] | extra["right"]
    if 1 not in coords and width not in coords:
        audit["reason"] = "ambiguous_projection"
        return None
    if audit.get("initial") == "skip-trimal":
        # Never mask or remove a primary tip when the longer export won.
        for record in ends.values():
            record["already_present"] = record["restored"]
            record["restored"] = 0
        if extensions:
            audit["already_present"] = len(extensions)
        return None
    if not extensions:
        return None
    order = (
        [("skip-trimal", j) for j in sorted(extra["left"])]
        + [("configured", j) for j in range(width)]
        + [("skip-trimal", j) for j in sorted(extra["right"])]
    )
    return _assemble(core, expanded, extensions, order, audit)
