"""Join verified reference projections to alignment outcomes without new searches."""

import json
from argparse import Namespace
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.cli.receipt import _Invocation
from twig.locus.locus_summary import _write_table
from twig.locus.transcript_review import _checked_baseline, _fragment_pairs, _propose
from twig.seqlab.family_workflow import _load_panel
from twig.seqlab.locus_evidence import (
    _frozen_panel,
    _mapped,
    _original_groups,
    _read_map,
)
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.legacy import upgrade_receipt


def _report_map(args):
    """Report alternative representatives per reference without automatic promotion."""
    invocation = _Invocation(args)
    baseline = args.reference_baseline.resolve()
    root = args.outdir.resolve()
    if root.exists():
        raise TwigError(f"Output already exists: {root}")
    signature = json.loads((baseline / "run.json").read_text())["signature"]
    prepared = Path(signature["prepared"])
    meta = upgrade_receipt(json.loads((prepared / "prepare.json").read_text()))
    transcript_samples = {
        t for t, k in meta["source_kind"].items() if k == "transcriptome"
    }
    groups = args.groups or signature["groups"]
    if len(set(groups)) != len(groups) or set(groups) - set(signature["groups"]):
        raise TwigError("Select unique groups included in the alignment project")
    evidence = signature.get("locus_evidence")
    parents = _original_groups(evidence, groups)
    panel, policy, _, pin = _load_panel(
        Namespace(prepared=prepared, groups=parents), all_eligible=True
    )
    if pin != signature["selection_sha256"] or policy != signature["coverage"]:
        raise TwigError("Baseline family selection or coverage rule differs")
    if evidence:
        panel = _frozen_panel(baseline, evidence, panel, groups)
    mapping, files = _read_map(args.reference_map, prepared, parents)
    if (
        evidence
        and evidence["reference_map"]
        and evidence["reference_map"]["sha256"] != mapping["sha256"]
    ):
        raise TwigError("Reference map differs from the one used in alignment")
    receipts = _checked_baseline(baseline, panel)
    root.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root.parent) as temp:
        dest = Path(temp) / "report"
        dest.mkdir()
        proposals, fragments = [], []

        def placements():
            for g, record in receipts.items():
                parent = evidence["groups"][g]["parent"] if evidence else g
                rows = _mapped(args.reference_map, files, parent)
                outcomes = {
                    p: (assembly, pre, post)
                    for _, p, assembly, pre, post in record["copies"]
                }
                if not outcomes.keys() <= rows.keys() or any(
                    rows[p]["assembly"] != r[0] for p, r in outcomes.items()
                ):
                    raise TwigError(
                        f"{g}: reference placements differ from the aligned roster"
                    )
                for ref in next(iter(rows.values()))["placements"]:
                    members = []
                    for p, (_, pre, post) in outcomes.items():
                        r = rows[p]
                        hit = r["placements"][ref]
                        row = dict(
                            r,
                            **hit,
                            family=g,
                            pre=pre,
                            post=post,
                            reference=ref,
                            isoform_winner=record["isoform_winners"].get(p, ""),
                        )
                        members.append(row)
                        yield row
                    for _, p, peer, original, hypothesis in _propose(
                        members, transcript_samples
                    ):
                        proposals.append(
                            dict(
                                family=g,
                                reference=ref,
                                candidate=p,
                                comparison_peer=peer,
                                source_winner=original,
                                hypothesis=hypothesis,
                            )
                        )
                    fragments.extend(
                        dict(r, reference=ref) for r in _fragment_pairs(members)
                    )

        _write_table(
            dest / "projected-placements.tsv",
            placements(),
            "family pid assembly parent_type contig parent reference pre post isoform_winner copy support flags disposition gene near_loci protein protein_qcov protein_scov chrom gstart gend strand mapq adjacent_genes intervals".split(),
        )
        _write_table(
            dest / "proposals.tsv",
            proposals,
            "family reference candidate comparison_peer source_winner hypothesis".split(),
        )
        _write_table(
            dest / "fragments.tsv",
            fragments,
            "family reference assembly first second protein".split(),
        )
        _atomic_json(
            dest / "review.json",
            dict(
                **invocation.fields(),
                rule_version="cached-projections-v1",
                status="completed",
                automatic_promotion=False,
                reference_map=mapping,
                baseline=str(baseline),
                baseline_sha256=digest_file(baseline / "run.json"),
                family_receipts={
                    g: digest_file(baseline / "twig-post" / g / "family.json")
                    for g in groups
                },
                files={p.name: digest_file(p) for p in dest.iterdir()},
            ),
        )
        dest.rename(root)
    print(f"Wrote reference diagnostics for {len(groups)} families to {root}")
