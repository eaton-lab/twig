"""Explore large pretrimmed families without replacing the full-family result."""

import csv
from argparse import Namespace
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np
from loguru import logger

from twig.locus.annotation import _translate, _unique_fasta
from twig.seqlab.protein_alignment import (
    _evidence_rows,
    _project,
    _protein_msa,
    _screen,
)
from twig.seqlab.species_blocks import _choose_cut, _landmark_masks, _species_context
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file


def _taxon(name, rows):
    row = rows.get(name, {})
    return (
        row.get("biological_taxon")
        or row.get("taxon")
        or (name.partition("__")[0] if "__" in name else "")
    )


def _complexity(pre, limits, options=None):
    """Estimate size and enrichment load from exactly the retained pretrim copies."""
    records = dict(_unique_fasta(pre))
    evidence = Path(str(pre.resolve()) + ".homolog-blocks.json")
    evidence_pin = digest_file(evidence) if evidence.is_file() else None
    evidence_rows = _evidence_rows(evidence if evidence_pin else None)
    flags = _screen(
        records, evidence if evidence_pin else None, [], reports=evidence_rows
    )
    if evidence_pin and digest_file(evidence) != evidence_pin:
        raise TwigError("Pretrim evidence changed during complexity assessment")
    sizes = list(map(len, records.values()))
    options = options or {}
    uncertain = sum(map(bool, flags.values()))
    # Without independent intact taxa hybrid routes directly to joint MACSE.
    # Actual site overlap can still force fallback later.
    intact_taxa = {_taxon(n, evidence_rows) for n in records if not flags[n]} - {""}
    can_enrich = options.get("engine", "hybrid") == "hybrid" and len(
        intact_taxa
    ) >= options.get("backbone-min-taxa", 3)
    metrics = dict(
        copies=len(records),
        nt=sum(sizes),
        uncertain=uncertain,
        additions=uncertain if can_enrich else 0,
        longest_nt=max(sizes, default=0),
        median_nt=median(sizes) if sizes else 0,
    )
    reasons = [
        k for k, threshold in limits.items() if threshold and metrics[k] > threshold
    ]
    return (
        records,
        flags,
        dict(
            **metrics,
            limits=limits,
            reasons=reasons,
            cds_sha256=digest_file(pre),
            evidence_sha256=evidence_pin,
        ),
    )


class _NoGuide(TwigError):
    """Insufficient biological diversity for a preview."""


def _guide(proteins, max_seeds, target, context=None):
    """Build a bounded protein word guide, splitting by edges solely to divide work."""
    import toytree

    words = {
        n: {p[i : i + 4] for i in range(len(p) - 3)}
        for n, p in sorted(proteins.items())
    }
    if len(words) < 3:
        raise _NoGuide(
            "At least three intact, informative proteins are required for a guide"
        )
    # Choose diverse landmarks, avoiding a quadratic matrix across all copies.
    # Word distances describe observed sets, not evolutionary branch lengths.
    names = list(words)
    nearest = np.ones(len(names))
    chosen = []
    columns = []
    shared = []
    for _ in range(min(len(names), max_seeds)):
        idx = max(range(len(names)), key=lambda i: (nearest[i], len(words[names[i]])))
        if nearest[idx] == 0:
            break
        chosen.append(idx)
        seed = words[names[idx]]
        hits = np.array([len(seed & w) for w in words.values()])
        union = np.array([len(w) + len(seed) for w in words.values()]) - hits
        col = 1 - hits / union
        shared.append(hits)
        columns.append(col)
        nearest = np.minimum(nearest, col)
    if len(chosen) < 3:
        raise _NoGuide(
            "Fewer than three distinct protein word sets; no supported subdivision"
        )
    matrix = np.column_stack(columns)
    overlaps = np.column_stack(shared)
    guide = toytree.infer.matrix_to_nj(matrix[chosen], negative_edges="allow")
    # Cut a balanced edge using the number of original rows attracted to each tip.
    # Final assignment below withholds weak and tied placements across blocks.
    weights = np.bincount(matrix.argmin(axis=1), minlength=len(chosen))
    edges = [
        frozenset(int(t.name) for t in node.iter_leaves())
        for node in guide
        if not node.is_root()
    ]
    masks = _landmark_masks(context, names, matrix, overlaps) if context else None
    blocks = []
    stack = [frozenset(range(len(chosen)))]
    while stack:
        group = stack.pop()
        total = sum(weights[i] for i in group)
        if total <= target or len(group) < 2:
            blocks.append(sorted(group))
            continue
        cuts = {e & group for e in edges if e & group and group - e}
        part = _choose_cut(group, cuts, weights, context, masks)
        stack.extend([group - part, part])
    assignments = {}
    for i, n in enumerate(names):
        ranked = sorted(
            (min(matrix[i, j] for j in ids), b) for b, ids in enumerate(blocks, 1)
        )
        dist, b = ranked[0]
        best = matrix[i].argmin()
        reason = "placed"
        if overlaps[i, best] < 3 or dist > 0.95:
            reason = "weak_overlap"
        elif len(ranked) > 1 and ranked[1][0] - dist < 0.02:
            reason = "competing_blocks"
        assignments[n] = (
            f"B{b:03}" if reason == "placed" else "",
            reason,
            names[chosen[best]],
            round(1 - dist, 6),
        )
    # Stable aliases avoid Newick metacharacters in original FASTA headers.
    for tip in guide[: guide.ntips]:
        tip.name = f"S{int(tip.name):04}"
    return guide.write(), [names[i] for i in chosen], assignments


def _preview(pre, out, *, target, landmarks, align, limits=None, species_tree=None):
    """Run the exploratory procedure and retain an explicit ledger of withheld copies."""
    start = monotonic()
    if target < 2 or landmarks < 3 or landmarks > 256:
        raise TwigError("Choose a target of at least two copies and 3–256 guide tips")
    if out.exists():
        raise TwigError(f"Choose a new preview directory: {out}")
    records, flags, stats = _complexity(pre, limits or {})
    evidence = Path(str(pre.resolve()) + ".homolog-blocks.json")
    rows = _evidence_rows(evidence if stats["evidence_sha256"] else None)
    proteins = {
        n: _translate(s).removesuffix("*")
        for n, s in records.items()
        if not flags[n] and len(s) >= 21
    }
    context = (
        _species_context(species_tree, {n: _taxon(n, rows) for n in records})
        if species_tree
        else None
    )
    try:
        tree, seeds, assign = _guide(proteins, landmarks, target, context)
    except _NoGuide as error:
        tree, seeds, assign = None, [], {}
        stats["unresolved"] = str(error)
    out.mkdir(parents=True)
    files = ["members.tsv"]
    if tree:
        (out / "guide.nwk").write_text(tree + "\n")
        files.append("guide.nwk")
    blocks = {}
    tips = {n: f"S{i:04}" for i, n in enumerate(seeds)}
    with (out / "members.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ("copy", "guide_tip", "block", "status", "closest_tip", "word_jaccard")
        )
        for n in records:
            b, reason, ref, score = assign.get(
                n,
                (
                    "",
                    ",".join(flags[n]) or ("no_guide" if n in proteins else "short"),
                    "",
                    "",
                ),
            )
            writer.writerow((n, tips.get(n, ""), b, reason, tips.get(ref, ""), score))
            if b:
                blocks.setdefault(b, {})[n] = records[n]
    summary = []
    for b, seqs in sorted(blocks.items()):
        folder = out / b
        folder.mkdir()

        def save(name, rows):
            path = folder / name
            path.write_text("".join(f">{k}\n{v}\n" for k, v in rows.items()))
            files.append(str(path.relative_to(out)))

        save("input.nt.fa", seqs)
        info = dict(
            block=b, copies=len(seqs), taxa=len({_taxon(n, rows) for n in seqs} - {""})
        )
        if align and len(seqs) >= 2:
            with TemporaryDirectory(dir=folder) as tmp:
                aa = _protein_msa({n: proteins[n] for n in seqs}, Path(tmp))
            nt = _project(seqs, aa)
            save("preview.nt.fa", nt)
            save("guide.aa.fa", aa)
            width = len(next(iter(nt.values())))
            info.update(
                width_nt=width,
                gap_fraction=sum(s.count("-") for s in nt.values()) / (width * len(nt)),
            )
        summary.append(info)
    if stats["evidence_sha256"] and digest_file(evidence) != stats["evidence_sha256"]:
        raise TwigError("Pretrim evidence changed during preview")
    if digest_file(pre) != stats["cds_sha256"]:
        raise TwigError("Input changed during preview")
    if context:
        report = context["report"]
        if digest_file(Path(report["path"])) != report["sha256"]:
            raise TwigError("Species tree changed during preview")
        stats["species_context"] = report
    stats.update(
        source=str(pre.resolve()),
        exploratory=True,
        blocks=summary,
        landmarks=len(seeds),
        target=target,
        placed=sum(len(v) for v in blocks.values()),
        aligned=sum(row["copies"] for row in summary if "width_nt" in row),
        files={rel: digest_file(out / rel) for rel in files},
        seconds=monotonic() - start,
    )
    _atomic_json(out / "preview.json", stats)
    return stats


def run_align_resolve(args: Namespace) -> None:
    """Build provisional blocks and optional codon projections for a large family.

    Args
    ----
    args : argparse.Namespace
        Pretrim FASTA, new output path, landmark budget, target size and alignment flag.

    Returns
    -------
    None
        Writes a guide, complete copy ledger, block inputs and a checksummed summary.

    Raises
    ------
    TwigError
        For invalid options, a reused output directory or stale evidence.
    OSError
        If source or destination cannot be accessed.
    """
    result = _preview(
        args.input,
        args.output,
        target=args.target,
        landmarks=args.landmarks,
        align=args.align_blocks,
    )
    if "unresolved" in result:
        logger.warning("No guide. {}. Inspect members.tsv.", result["unresolved"])
    logger.info(
        "Exploratory blocks: {}. Placed {}/{} copies. Inspect {} before any inference.",
        len(result["blocks"]),
        result["placed"],
        result["copies"],
        args.output / "members.tsv",
    )
