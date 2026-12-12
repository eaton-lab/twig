"""Advisory tests of overlap within a translated guide, before codon alignment."""

from math import ceil
from tempfile import TemporaryDirectory
from pathlib import Path

from twig.locus.annotation import _translate, _unique_fasta
from twig.seqlab.protein_alignment import _protein_msa, _screen
from twig.seqlab.orthogroup_cds import _coverage_counts
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file


def _assess_core(msa, taxa, backbone, policy):
    """Find one guide window covered by the same copies and the required taxa."""
    width = len(next(iter(msa.values()), ""))
    rules = {
        k: (v["min_taxa"], set(v["taxa"]))
        for k, v in policy.get("coverage_groups", {}).items()
    }
    if not rules:
        rules = {"all": (max(1, policy.get("min_taxa", 1)), set(taxa.values()))}
    names = list(msa)
    scores = {n: 0 for n in names}
    best = None
    total = supported = 0
    good = frozenset("ACDEFGHIKLMNPQRSTVWY")
    for i in range(width):
        present = {n for n in names if msa[n][i] in good}
        in_column = {taxa[n] for n in present}
        total += len(present)
        if not _coverage_counts(in_column, rules)[1]:
            supported += len(present)
        for n in names:
            scores[n] += int(n in present)
            if i >= 25:
                scores[n] -= int(msa[n][i - 25] in good)
        if i < 24:
            continue
        covered = {n for n in names if scores[n] >= 20}
        anchor = covered & backbone
        counts, failed = _coverage_counts({taxa[n] for n in anchor}, rules)
        # A valid study quorum comes first. Break ties deterministically toward
        # wider copy representation, then the earliest interval.
        rank = (not failed, len(anchor), len(covered), -i)
        if best is None or rank > best[0]:
            best = rank, i - 24, sorted(covered), counts, failed
    _, start, covered, counts, failed = best or ((), None, [], {}, list(rules))
    reasons = []
    if failed:
        reasons.append("no_window_with_required_backbone_taxa")
    if len(covered) < ceil(0.8 * len(names)):
        reasons.append("copies_cover_different_regions")
    if total and supported < 0.5 * total:
        reasons.append("little_sequence_shared_across_required_taxa")
    return dict(
        status="warning" if reasons else "pass",
        reasons=reasons,
        guide_width=width,
        window_aa0=[start, start + 25] if start is not None else None,
        covered=covered,
        outside=sorted(set(names) - set(covered)),
        backbone=sorted(backbone),
        taxa_in_window=counts,
        failed_groups=failed,
        copies=len(names),
        shared_residue_fraction=supported / total if total else None,
    )


def _write_core(pre, policy):
    """Write a source-bound advisory without modifying the submitted CDS or routing."""
    records = dict(_unique_fasta(pre))
    evidence = Path(str(pre.resolve()) + ".homolog-blocks.json")
    flags = _screen(records, evidence if evidence.exists() else None, [])
    proteins = {
        n: _translate(s.upper()).removesuffix("*").replace("*", "X")
        for n, s in records.items()
    }
    assessable = {n: s for n, s in proteins.items() if s and set(s) - {"X"}}
    if len(assessable) < 2:
        result = dict(status="unassessed", reasons=["too_few_translatable_copies"])
    else:
        try:
            with TemporaryDirectory(dir=pre.parent) as temp:
                msa = _protein_msa(assessable, Path(temp))
        except (TwigError, OSError) as exc:
            # Failure to estimate a guide must not become a biological exclusion.
            result = dict(
                status="unassessed", reasons=["guide_unavailable"], detail=str(exc)
            )
        else:
            width = len(next(iter(msa.values())))
            for n in records.keys() - msa.keys():
                msa[n] = "-" * width
            result = _assess_core(
                msa,
                {
                    n: policy.get("taxon_map", {}).get(
                        n.split("__", 1)[0], n.split("__", 1)[0]
                    )
                    for n in records
                },
                {n for n in records if not flags[n]},
                policy,
            )
    result.update(
        schema_version=1,
        cds_sha256=digest_file(pre),
        policy=policy,
        pre_evidence_sha256=digest_file(evidence) if evidence.is_file() else None,
    )
    _atomic_json(Path(str(pre) + ".shared-core.json"), result)
    return result
