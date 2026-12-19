"""Flag isolated rescue placements from existing per-copy, alignment and tree evidence."""

import csv
import json
from argparse import Namespace
from collections import defaultdict
from itertools import combinations
from math import isfinite
from pathlib import Path
from statistics import median

import numpy as np
import toytree

from twig.locus.annotation import _TABLE
from twig.seqlab.align_cds import _profile_records
from twig.seqlab.align_review import _index, _rows
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

# Pilot thresholds are advisory. Ratios are relative to this family's retained copies.
_MIN_CODONS = 30
_IDENTITY_RATIO = 0.60
_BRANCH_RATIO = 3.0
_GC3_SHIFT = 0.15
_FIELDS = (
    "orthogroup protein_id assembly warning comparison_samples comparison_assembly_pairs "
    "called_codons median_shared_codons focal_identity backbone_identity identity_ratio "
    "terminal_length backbone_terminal_length branch_ratio gc3_difference "
    "alignment_sha256 tree_sha256 copies_sha256"
).split()


def _profiles(seqs):
    # A zero residue code masks stops, ambiguous codons, gaps and frameshifts together.
    profiles = {}
    gc3 = {}
    for name, seq in seqs.items():
        codons = [seq[i : i + 3] for i in range(0, len(seq), 3)]
        residues = "".join(_TABLE.get(c, "*") for c in codons).replace("*", "\x00")
        profiles[name] = np.frombuffer(residues.encode("ascii"), dtype=np.uint8)
        gc3[name] = np.array([c[-1] in "GC" for c in codons])
    return profiles, gc3


def _assembly_median(groups):
    return median(median(values) for values in groups.values()) if groups else None


def _screen_copy(focal, anchors, samples, lengths, aa, gc3):
    """Compare the same callable region and give each comparator assembly equal weight."""
    identity, delta, shared, branches, background = (
        defaultdict(list) for _ in range(5)
    )
    query = aa[focal]
    comparable = []
    for other in anchors:
        tax = samples[other]
        if tax == samples[focal]:
            continue
        mask = (query != 0) & (aa[other] != 0)
        overlap = int(mask.sum())
        if overlap < _MIN_CODONS:
            continue
        comparable.append(other)
        shared[tax].append(overlap)
        branches[tax].append(lengths[other])
        identity[tax].append(float(np.mean(query[mask] == aa[other][mask])))
        delta[tax].append(float(gc3[focal][mask].mean() - gc3[other][mask].mean()))

    for a, b in combinations(comparable, 2):
        if samples[a] == samples[b]:
            continue
        # Compare background identity only at codons callable in the focal copy too.
        mask = (query != 0) & (aa[a] != 0) & (aa[b] != 0)
        if mask.sum() >= _MIN_CODONS:
            background[tuple(sorted((samples[a], samples[b])))].append(
                float(np.mean(aa[a][mask] == aa[b][mask]))
            )

    observed, expected = _assembly_median(identity), _assembly_median(background)
    typical_branch = _assembly_median(branches)
    identity_ratio = observed / expected if expected else None
    branch_ratio = lengths[focal] / typical_branch if typical_branch else None
    gc3_difference = _assembly_median(delta)
    warning = "insufficient_evidence"
    if (
        len(identity) >= 3
        and len(background) >= 3
        and None not in (identity_ratio, branch_ratio)
    ):
        warning = "no_joint_warning"
        if identity_ratio < _IDENTITY_RATIO and branch_ratio >= _BRANCH_RATIO:
            warning = (
                "priority_review"
                if abs(gc3_difference) >= _GC3_SHIFT
                else "isolated_copy"
            )
    return dict(
        warning=warning,
        comparison_samples=len(identity),
        comparison_assembly_pairs=len(background),
        called_codons=int(np.count_nonzero(query)),
        median_shared_codons=_assembly_median(shared),
        focal_identity=observed,
        backbone_identity=expected,
        identity_ratio=identity_ratio,
        terminal_length=lengths[focal],
        backbone_terminal_length=typical_branch,
        branch_ratio=branch_ratio,
        gc3_difference=gc3_difference,
    )


def _family_rows(src, family, included, copies_sha):
    candidates = [n for n, r in included.items() if r["baseline_status"] == "excluded"]
    if not candidates:
        return []
    g = family["orthogroup"]
    path = (src / family["tree"]).resolve()
    if not path.is_relative_to(src) or digest_file(path) != family["tree_sha256"]:
        raise TwigError(f"{g}: invalid inferred tree or checksum")
    alignment = path.with_name("reviewed.nt.fa")
    if digest_file(alignment) != family["alignment_sha256"]:
        raise TwigError(f"{g}: reviewed alignment checksum mismatch")
    seqs = _profile_records(alignment, aligned=True)
    tree = toytree.tree(path, internal_labels="name")
    if tree.is_rooted():
        tree = tree.unroot()
    lengths = {n.name: n.dist for n in tree[: tree.ntips]}
    if (
        len(lengths) != tree.ntips
        or lengths.keys() != included.keys()
        or seqs.keys() != included.keys()
        or not all(isfinite(v) and v >= 0 for v in lengths.values())
    ):
        raise TwigError(f"{g}: inconsistent tips or branch lengths")
    aa, gc3 = _profiles(seqs)
    anchors = [n for n, r in included.items() if r["baseline_status"] == "retained"]
    samples = {n: r["assembly"] for n, r in included.items()}
    return [
        dict(
            orthogroup=g,
            protein_id=n,
            assembly=samples[n],
            alignment_sha256=family["alignment_sha256"],
            tree_sha256=family["tree_sha256"],
            copies_sha256=copies_sha,
            **_screen_copy(n, anchors, samples, lengths, aa, gc3),
        )
        for n in sorted(candidates)
    ]


def _rescue_fits(src, groups=None, review_copies=None):
    """Compute the same checksum-bound observations for CLI and session consumers."""
    if json.loads((src / "run.json").read_text())["status"] != "completed":
        raise TwigError("Incomplete tree-infer run")
    families = _index(
        _rows(
            src / "trees.tsv",
            "orthogroup decision status tree tree_sha256 alignment_sha256 tips",
        ),
        "orthogroup",
    )
    copies = src / "copies.tsv"
    copies_sha = digest_file(copies)
    by_family = defaultdict(dict)
    for row in _rows(
        copies,
        "orthogroup protein_id assembly decision baseline_status in_inferred_tree alignment_sha256 tree_sha256",
    ):
        g, n = row["orthogroup"], row["protein_id"]
        family = families.get(g)
        if (
            not family
            or row["decision"] != family["decision"]
            or row["alignment_sha256"] != family["alignment_sha256"]
            or row["tree_sha256"] != family["tree_sha256"]
            or row["baseline_status"] not in {"retained", "excluded", "unassessed"}
            or row["in_inferred_tree"] not in {"True", "False"}
        ):
            raise TwigError(f"{g}/{n}: inconsistent inference record")
        if row["in_inferred_tree"] == "True":
            if (
                not n
                or not row["assembly"]
                or n in by_family[g]
                or family["status"] != "completed"
            ):
                raise TwigError(f"{g}/{n}: missing or duplicate included copy")
            by_family[g][n] = row
    for g, family in families.items():
        if family["decision"] == "alternative" and (groups is None or g in groups):
            if family["status"] != "completed" or len(by_family[g]) != int(
                family["tips"]
            ):
                raise TwigError(f"{g}: incomplete alternative fit")
            if review_copies is not None:
                for pid, record in by_family[g].items():
                    source = review_copies[g].get(pid)
                    if not source or any(
                        source[k] != record[k] for k in ("assembly", "baseline_status")
                    ):
                        raise TwigError(
                            f"{g}/{pid}: rescue fit differs from the original copy roster"
                        )
            rows = _family_rows(src, family, by_family[g], copies_sha)
            if rows:
                yield (src / family["tree"]).resolve(), rows


def run_tree_rescue_check(args: Namespace) -> Path:
    """Screen newly included copies in a completed tree-infer result.

    Args
    ----
    args : Namespace
        Inferred directory and new TSV output path. Only alternative fits
        with newly included copies are evaluated.

    Returns
    -------
    Path
        Advisory per-copy TSV with within-family ratios and input checksums.
        An empty table means no newly included copies were found.

    Raises
    ------
    TwigError
        If provenance is inconsistent or the output already exists.
    OSError
        If an input or output cannot be accessed.
    """
    src = args.inferred.resolve()
    out = args.output.resolve()
    if out.exists():
        raise TwigError(f"Choose a new output TSV: {out}")
    result = [row for _, rows in _rescue_fits(src) for row in rows]
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, _FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(result)
    return out
