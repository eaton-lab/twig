"""Summarize post-filter evidence across selected attempts without rerunning tools."""

import csv
import json
from pathlib import Path

from loguru import logger

from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader


def _post_report(root, scratch):
    """Include both alternatives, including scientific rejections, in the snapshot."""
    metrics = (
        "copies",
        "samples",
        "nt_columns",
        "callable_nt",
        "shared_codons",
        "informative_nt_sites",
        "assembly_codon_occupancy",
    )
    losses = ("copies", "callable_nt", "shared_codons", "informative_nt_sites")
    selected = severe = compared = checked = trimmed = vetoes = previews = 0
    with (scratch / "families.tsv").open() as families, (
        scratch / "post-filter.tsv"
    ).open("x") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "orthogroup",
                "candidate",
                "selected",
                "status",
                "coverage",
                "score",
                "half_or_more_lost_after_edges",
                "stage",
                *metrics,
                *("lost_" + k for k in losses),
                "local_check",
                "weak_blocks",
                "supported_blocks",
                "unassessed_blocks",
                "protected_blocks",
                "check_scope",
            )
        )
        for row in DictReader(families, delimiter="\t"):
            group = row["orthogroup"]
            receipt = root / "twig-post" / group / "family.json"
            if not receipt.is_file():
                continue
            # A retry may publish an attempt elsewhere. Reading the first
            # attempt's path would resurrect stale or partial diagnostics.
            reports = [
                (rel, sha)
                for rel, sha in json.loads(receipt.read_bytes())["files"].items()
                if Path(rel).name == "filtered.adaptive.json"
            ]
            if not reports:
                continue
            ((rel, sha),) = reports
            path = (root / rel).resolve()
            if not path.is_relative_to(root.resolve()) or digest_file(path) != sha:
                raise TwigError(f"{group}: stale adaptive post-filter report")
            report = json.loads(path.read_bytes())
            winner = report["selected"]
            trials = report["candidates"]
            local = report.get("local_homology", {})
            if local:
                checked += 1
                previews += bool(local.get("preview"))
                trimmed += local["status"] == "trimmed"
                vetoes += local["status"] == "veto"
            counts = [
                sum(b["status"] == label for b in local.get("blocks", []))
                for label in ("weak", "supported", "unassessed", "protected")
            ]
            if winner:
                compared += 1
                selected += winner == "skip-trimal"
                severe += trials["configured"].get(
                    "half_or_more_lost_after_edges", False
                )
            for name, r in trials.items():
                for stage, values in (r["stages"] or {"unavailable": {}}).items():
                    writer.writerow(
                        (
                            group,
                            name,
                            int(winner == name),
                            r["status"],
                            r["coverage"],
                            r["score"],
                            r.get("half_or_more_lost_after_edges"),
                            stage,
                            *(values.get(k) for k in metrics),
                            *(values.get("lost", {}).get(k) for k in losses),
                            local.get("status", "disabled"),
                            *counts,
                            local.get("scope", "recovered" if local else "disabled"),
                        )
                    )
    if previews:
        logger.info(
            "Prepared {} optional block previews for tree-infer --block-sensitivity.",
            previews,
        )
    if checked and (trimmed or vetoes):
        logger.info(
            "Trimmed weak blocks in {} families. Retained the fallback export in {}.",
            trimmed,
            vetoes,
        )
    logger.info(
        "Compared post filters for {} families. Skipped trimAl for {}. Configured filtering lost at least half the callable bases after edge trimming in {}. See post-filter.tsv.",
        compared,
        selected,
        severe,
    )
