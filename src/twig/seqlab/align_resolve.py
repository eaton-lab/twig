"""Explore large pretrimmed families without replacing the full-family result."""

import csv
import hashlib
import json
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
    inputs = names, matrix, overlaps, chosen, weights, edges, target
    assignments = _partition(*inputs, context)
    if context:
        # Compare copy memberships rather than block labels, which can permute.
        changed = any(c["changed"] for c in context["report"]["cuts"])
        context["plain"] = _partition(*inputs, None) if changed else assignments
    # Stable aliases avoid Newick metacharacters in original FASTA headers.
    for tip in guide[: guide.ntips]:
        tip.name = f"S{int(tip.name):04}"
    return guide.write(), [names[i] for i in chosen], assignments


def _partition(names, matrix, overlaps, chosen, weights, edges, target, context):
    """Reuse one guide and distance matrix for the two alternative cuts."""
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
    return assignments


def _comparison(path, records, plain, guided):
    """Count lost and gained comparisons per copy without building all pairs."""
    from collections import Counter

    def labels(n):
        return plain.get(n, ("",))[0], guided.get(n, ("",))[0]

    pairs = Counter(labels(n) for n in records)
    before = Counter()
    after = Counter()
    for (a, b), n in pairs.items():
        before[a] += n
        after[b] += n
    lost = gained = newly_placed = withheld = 0
    with path.open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(
            (
                "copy",
                "sequence_block",
                "guided_block",
                "lost_partners",
                "gained_partners",
            )
        )
        for n in records:
            a, b = labels(n)
            kept = pairs[a, b] - 1 if a and b else 0
            removed = before[a] - 1 - kept if a else 0
            added = after[b] - 1 - kept if b else 0
            lost += removed
            gained += added
            newly_placed += int(bool(b) and not a)
            withheld += int(bool(a) and not b)
            writer.writerow((n, a, b, removed, added))
    # A separated pair affects both partners' rows.
    return dict(
        newly_placed=newly_placed,
        newly_withheld=withheld,
        lost_pairs=lost // 2,
        gained_pairs=gained // 2,
    )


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
        impact = _comparison(
            out / "comparison.tsv", records, context.get("plain", {}), assign
        )
        files.append("comparison.tsv")
        report["impact"] = impact
        if impact["lost_pairs"] or impact["newly_withheld"]:
            logger.warning(
                "{}: {} newly unplaced copies and {} previously grouped pairs now apart or unplaced. Inspect comparison.tsv.",
                out.name,
                impact["newly_withheld"],
                impact["lost_pairs"],
            )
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


def _deferred_inputs(root):
    """Freeze deferred work at discovery, ignoring unstarted or pending families."""
    from twig.seqlab.orthogroup_cds import GROUP_LABEL

    root = root.resolve()
    run = root / "run.json"
    groups = json.loads(run.read_bytes())["signature"]["groups"]
    if len(groups) != len(set(groups)) or any(
        not GROUP_LABEL.fullmatch(g) for g in groups
    ):
        raise TwigError("Invalid alignment project group list")
    for g in groups:
        receipt = root / "twig-post" / g / "family.json"
        if not receipt.is_file():
            continue
        raw = receipt.read_bytes()
        doc = json.loads(raw)
        if doc["family"][0] != g:
            raise TwigError(f"{g}: mismatched alignment receipt")
        if doc["family"][1] != "deferred":
            continue
        pre = root / "twig-pre" / g / "pre.nt.fa"
        # A missing evidence sidecar could silently turn a flagged copy into a seed.
        for suff in ("", ".homolog-blocks.json"):
            path = Path(str(pre) + suff)
            pin = doc["files"].get(str(path.relative_to(root)))
            if suff and not pin and not path.exists():
                continue
            if (
                not path.is_file()
                or not path.resolve().is_relative_to(root)
                or digest_file(path) != pin
            ):
                raise TwigError(f"{g}: missing or changed deferred input {path}")
        yield g, pre, receipt, hashlib.sha256(raw).hexdigest()


def _preview_project(args, options):
    """Write the project receipt only after every selected preview is complete."""
    out = args.output
    root = args.input.resolve()
    if out.exists() or out.resolve().is_relative_to(root):
        raise TwigError("Choose a new preview directory outside the alignment project")
    run = root / "run.json"
    run_pin = digest_file(run)
    tree_pin = digest_file(args.species_tree) if args.species_tree else None
    inputs = list(_deferred_inputs(root))
    if not inputs:
        raise TwigError("No deferred family receipts found")
    summary = []
    for group, pre, receipt, pin in inputs:
        result = _preview(pre, out / group, **options)
        doc = json.loads(receipt.read_bytes())
        if (
            digest_file(receipt) != pin
            or result.get("species_context", {}).get("sha256") != tree_pin
        ):
            raise TwigError(f"{group}: source changed during preview")
        for suffix, key in (
            ("", "cds_sha256"),
            (".homolog-blocks.json", "evidence_sha256"),
        ):
            rel = str(pre.relative_to(root)) + suffix
            if doc["files"].get(rel) != result[key]:
                raise TwigError(f"{group}: input differs from deferred receipt")
        summary.append(
            dict(
                group=group,
                receipt_sha256=pin,
                preview_sha256=digest_file(out / group / "preview.json"),
                copies=result["copies"],
                placed=result["placed"],
                aligned=result["aligned"],
            )
        )
        logger.info(
            "{}: placed {}/{} copies", group, result["placed"], result["copies"]
        )
    if digest_file(run) != run_pin:
        raise TwigError("Alignment run changed during preview")
    _atomic_json(
        out / "previews.json",
        dict(
            exploratory=True,
            project=str(root),
            run_sha256=run_pin,
            species_tree_sha256=tree_pin,
            families=summary,
        ),
    )
    logger.info(
        "Recorded {} deferred previews in {}", len(inputs), out / "previews.json"
    )


def run_align_resolve(args: Namespace) -> None:
    """Build provisional blocks and optional codon projections for a large family.

    Args
    ----
    args : argparse.Namespace
        Pretrim FASTA or deferred project, output directory, optional species
        guide, landmark budget, target size and alignment flag.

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
    options = dict(
        target=args.target,
        landmarks=args.landmarks,
        align=args.align_blocks,
        species_tree=args.species_tree,
    )
    if args.deferred:
        _preview_project(args, options)
        return
    if not args.input.is_file():
        raise TwigError("Supply a pretrimmed FASTA or use --deferred for a project")
    result = _preview(args.input, args.output, **options)
    if context := result.get("species_context"):
        logger.info(
            "Species guide: {} matched taxa, {} unmatched. Changed {} of {} cuts.",
            len(context["matched_taxa"]),
            len(context["unmapped_taxa"]),
            sum(c["changed"] for c in context["cuts"]),
            len(context["cuts"]),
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
