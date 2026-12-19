"""Assemble evidence-backed, opt-in inputs for codon profile alignment."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from argparse import Namespace
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.locus.annotation import _translate
from twig.seqlab.align_cds import _parse_fasta_records, _write_fasta_records
from twig.seqlab.align_pre import get_scores
from twig.seqlab.isoform_naming import groups_from_parent_map
from twig.utils import TwigError
from twig.utils.provenance import capture_artifact, provenance_workflow
from twig.utils.legacy import DictReader

_MODEL_STATES = {
    "intact",
    "disrupted",
    "partial",
    "conflict",
    "off_locus",
    "unreviewed",
}
_HOMOLOGY_STATES = {"supported", "rejected", "untested"}
_EVIDENCE_COLUMNS = {
    "sequence_id",
    "cds_sha256",
    "model_status",
    "homology_status",
    "evidence_reference",
}


def _read_cds(path: Path) -> dict[str, str]:
    records = {}
    for header, raw in _parse_fasta_records(path):
        name = header.split(maxsplit=1)[0] if header else ""
        seq = raw.upper()
        if not name or name in records or not seq or set(seq) - set("ACGTRYSWKMBDHVN"):
            raise TwigError(f"{path}: invalid CDS or repeated FASTA ID {name!r}")
        records[name] = seq
    return records


def _digest(seq: str) -> str:
    return hashlib.sha256(seq.encode("ascii")).hexdigest()


def _read_evidence(path: Path, sources: dict[str, str]) -> dict[str, dict[str, str]]:
    """Bind external observations to the exact original, untrimmed CDS."""
    evidence = {}
    with path.open(newline="") as stream:
        reader = DictReader(stream, delimiter="\t")
        if not _EVIDENCE_COLUMNS <= set(reader.fieldnames or ()):
            raise TwigError(
                f"{path}: required evidence columns are {sorted(_EVIDENCE_COLUMNS)}"
            )
        for entry in reader:
            name = entry.get("sequence_id")
            if (
                None in entry
                or name not in sources
                or name in evidence
                or entry["cds_sha256"] != _digest(sources[name])
                or entry["model_status"] not in _MODEL_STATES
                or entry["homology_status"] not in _HOMOLOGY_STATES
                or entry.get("placement_status", "") not in ("", "defer")
                or not entry["evidence_reference"]
            ):
                raise TwigError(
                    f"{path}:{reader.line_num}: invalid evidence for {name!r}"
                )
            evidence[name] = entry
    return evidence


def _alignment_role(
    member: dict, confirmed_parent: bool, present_in_pre: bool, strong_pretrim: bool
) -> tuple[str, str]:
    """Evaluate source concerns before deciding whether alignment scores suffice."""
    model = member["model_status"]
    homology = member["homology_status"]
    if model in {"conflict", "off_locus"} or homology == "rejected":
        return "review", "conflicting_model_or_homology"
    if model == "disrupted":
        return "defer_low", "independently_supported_disruption"
    if model == "partial" and not member["internal_stop_codons"]:
        return "defer_standard", "verified_partial_model"
    if member["coding_warning"]:
        return "review", "coding_warning_requires_locus_review"
    if member["placement_status"] == "defer":
        return "defer_standard", "deferred_for_a_targeted_retry"
    if not present_in_pre or not strong_pretrim:
        return "defer_standard", "weak_or_missing_pretrim_placement"
    if not confirmed_parent:
        return "defer_standard", "unresolved_gene_parent"
    return "backbone", "representative_with_supported_pretrim_alignment"


def _write_roles(
    path: Path, rows: list[dict], sources: dict[str, str], pre: dict[str, str]
) -> None:
    with TemporaryDirectory(prefix=".twig-align-roles-", dir=path.parent) as work:
        folder = Path(work) / "results"
        folder.mkdir()
        backbone = [
            (row["sequence_id"], pre[row["sequence_id"]])
            for row in rows
            if row["role"] == "backbone"
        ]
        additions = [
            (row["sequence_id"], sources[row["sequence_id"]])
            for row in rows
            if row["addition_eligible"]
        ]
        low = [
            row["sequence_id"]
            for row in rows
            if row["addition_eligible"] and row["role"] == "defer_low"
        ]
        with (folder / "roles.tsv").open("w", newline="") as stream:
            writer = csv.DictWriter(
                stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(rows)
        _write_fasta_records(backbone, folder / "backbone.cds.fa")
        _write_fasta_records(additions, folder / "additions.cds.fa")
        (folder / "less-reliable.regex").write_text(
            "".join(f"^{re.escape(name)}$\n" for name in low)
        )
        counts = Counter(row["role"] for row in rows)
        summary = {
            "roles": dict(counts),
            "backbone_copies": len(backbone),
            "addition_copies": len(additions),
            "less_reliable_additions": len(low),
            "profile_ready": len(backbone) >= 2 and bool(additions),
        }
        (folder / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        folder.rename(path)


@provenance_workflow
def run_align_roles(args: Namespace) -> None:
    """Report copy roles and export inputs for an optional profile-alignment trial.

    Args
    ----
    args : argparse.Namespace
        Prepared and pretrimmed CDS files, parent map, optional recovered
        candidates and checksum-bound evidence, and backbone thresholds.

    Returns
    -------
    None
        Writes a per-copy table and corresponding trial inputs to a new directory.

    Raises
    ------
    TwigError
        If the evidence, source IDs, scores, or output directory are inconsistent.
    OSError
        If inputs cannot be read or the output cannot be written.
    """
    if args.outpath.exists() or args.outpath.is_symlink():
        raise TwigError(f"Choose a new role output directory: {args.outpath}")
    if not all(
        0 <= value <= 1
        for value in (args.min_internal_homology, args.min_retained_fraction)
    ):
        raise TwigError("Backbone thresholds must lie between zero and one")
    scores_path = args.pre.with_suffix(args.pre.suffix + ".trim_info")
    if not scores_path.is_file():
        raise TwigError(f"MACSE pretrim scores are required: {scores_path}")
    original = _read_cds(args.input)
    pre = _read_cds(args.pre)
    extra = _read_cds(args.candidates) if args.candidates else {}
    if not original or extra.keys() & original.keys() or pre.keys() - original.keys():
        raise TwigError(
            "Prepared, pretrimmed and supplemental CDS IDs are inconsistent"
        )
    sources = original | extra
    for role, path in (
        ("pretrimmed_cds", args.pre),
        ("isoform_parent_map", args.isoform_parent_map),
        ("supplemental_candidates", args.candidates),
        ("independent_evidence", args.evidence),
    ):
        if path:
            capture_artifact(path, role)
    try:
        scores = get_scores(args.pre)
    except (ValueError, IndexError) as error:
        raise TwigError(f"Invalid pretrim scores in {scores_path}") from error
    if scores.keys() != original.keys():
        raise TwigError("MACSE pretrim scores disagree with the prepared records")
    for name, seq in original.items():
        score = scores[name]
        if score.initial_length != len(seq) or not 0 <= score.homology_internal <= 1:
            raise TwigError(f"Invalid MACSE pretrim scores for {name}")
        if name in pre:
            # MACSE trimming can remove several intervals. Each exported base
            # must still occur in order in the corresponding original CDS.
            source_bases = iter(seq)
            if not all(base in source_bases for base in pre[name]):
                raise TwigError(f"Pretrimmed CDS disagrees with source for {name}")
    groups, parent_status = groups_from_parent_map(
        list(sources), args.isoform_parent_map
    )
    evidence = _read_evidence(args.evidence, sources) if args.evidence else {}
    rows = {}
    for group, members in groups.items():
        representatives = pre.keys() & set(members)
        if len(representatives) > 1:
            raise TwigError(f"Multiple pretrimmed copies for gene parent {group}")
        admitted = []
        for name in members:
            seq = sources[name]
            translation = _translate(seq).removesuffix("*")
            review = evidence.get(name, {})
            score = scores.get(name)
            retained_fraction = len(pre.get(name, "")) / len(seq)
            status = parent_status[name]
            row = dict(
                sequence_id=name,
                cds_sha256=_digest(seq),
                source="prepare" if name in original else "supplemental",
                gene_group=group,
                parent_status=status,
                pre_retained=name in pre,
                pre_homology_internal=score.homology_internal if score else "",
                pre_retained_fraction=round(retained_fraction, 6),
                cds_length=len(seq),
                internal_stop_codons=translation.count("*"),
                terminal_partial_nt=len(seq) % 3,
                coding_warning=bool(
                    len(seq) % 3
                    or "*" in translation
                    or not translation
                    or translation.count("X") > 0.02 * len(translation)
                ),
                model_status=review.get("model_status", "unreviewed"),
                homology_status=review.get("homology_status", "untested"),
                evidence_reference=review.get("evidence_reference", ""),
                placement_status=review.get("placement_status", ""),
            )
            if representatives and name not in representatives:
                role, reason = (
                    "alternate_isoform",
                    "pretrim_selected_another_parent_representative",
                )
            else:
                role, reason = _alignment_role(
                    row,
                    status
                    in {
                        "explicit_gff_parent",
                        "explicit_transcript_parent",
                        "explicit_assembler_parent",
                    },
                    name in pre,
                    bool(
                        score
                        and score.homology_internal >= args.min_internal_homology
                        and retained_fraction >= args.min_retained_fraction
                    ),
                )
            eligible = (
                role in {"defer_standard", "defer_low"}
                and row["homology_status"] == "supported"
            )
            if eligible:
                admitted.append(name)
            rows[name] = row | dict(
                role=role, reason=reason, addition_eligible=eligible
            )
        if len(admitted) > 1:
            # The pretrim run had no surviving representative. Avoid treating
            # competing isoforms of that parent as independent rescued copies.
            for name in admitted:
                rows[name].update(
                    addition_eligible=False,
                    reason="multiple_supported_isoforms_require_review",
                )
    args.outpath.parent.mkdir(parents=True, exist_ok=True)
    _write_roles(args.outpath, list(rows.values()), sources, pre)
    for produced in args.outpath.iterdir():
        capture_artifact(produced, "alignment_roles_output")
    print(f"Wrote alignment roles for {len(rows)} copies to {args.outpath}")
