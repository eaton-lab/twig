"""Publish the core-first evidence and the outcome of ordinary post-filtering."""

import csv
import json
from pathlib import Path

from loguru import logger

from twig.locus.annotation import _TABLE, _unique_fasta
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader

_SENSE = frozenset(codon for codon, aa in _TABLE.items() if aa != "*")
_SCORES = ("shared", "query_sites", "core_sites", "matches", "overlap", "identity")
_FIELDS = (
    "orthogroup protein_id assembly flags frame_route frame_reason macse markers "
    "partial_codons_1based placed_by placement_reason".split()
    + list(_SCORES)
    + (
        "family_status family_coverage post_status tree_eligible callable_codons "
        "alignment_codons post_coverage low_coverage engine_path"
    ).split()
)


def _artifact(root, files, stage, group, name):
    """Follow only the receipt's chosen attempt, even when a first attempt survives."""
    paths = [p for p in files if Path(p).parts[-3:] == (stage, group, name)]
    if len(paths) != 1:
        raise TwigError(f"{group}: expected one core-first {name} in the receipt")
    path = root / paths[0]
    if (
        not path.resolve().is_relative_to(root)
        or not path.is_file()
        or digest_file(path) != files[paths[0]]
    ):
        raise TwigError(f"{group}: invalid core-first evidence in {name}")
    return path


def _coverage(path, retained):
    """Count complete sense codons on the whole final alignment axis, including gaps."""
    counts = {}
    width = None
    for name, sequence in _unique_fasta(path):
        if width is None:
            width = len(sequence)
        if not width or len(sequence) != width or width % 3:
            raise TwigError(f"Expected a rectangular codon alignment in {path}")
        seq = sequence.upper()
        counts[name.split()[0]] = sum(
            seq[i : i + 3] in _SENSE for i in range(0, width, 3)
        )
    if counts.keys() != retained:
        raise TwigError(f"Core-first retained IDs disagree with {path}")
    return counts, (width or 0) // 3


def _rows(root, family):
    """Join placements by first FASTA token and retain reasons for rejected copies."""
    group = family["orthogroup"]
    status = family["status"]
    if status not in {"completed", "rejected"}:
        return
    doc = json.loads((root / "twig-post" / group / "family.json").read_bytes())
    if (
        doc["family"][:3] != [group, status, family["coverage"]]
        or doc["family"][-1] != family["sha256"]
    ):
        raise TwigError(f"{group}: inconsistent family receipt for core audit")
    selected = {
        pid: (assembly, post)
        for _, pid, assembly, pre, post in doc["copies"]
        if pre == "retained"
    }
    if not selected and status == "rejected":
        # Pretrim can reject a family before there is an engine decision.
        return
    files = doc["files"]
    path = _artifact(root, files, "twig-align", group, "aligned.nt.fa.engine.json")
    engine = json.loads(path.read_bytes())
    placements = engine["placements"]
    headers = {name.split()[0]: name for name in placements}
    if (
        engine["used"] != "core-first"
        or len(headers) != len(placements)
        or headers.keys() != selected.keys()
        or placements.keys() != engine["flags"].keys()
    ):
        raise TwigError(
            f"{group}: core-first placements disagree with selected representatives"
        )

    counts = {}
    if status == "completed":
        post = _artifact(root, files, "twig-post", group, "filtered.nt.fa")
        retained = {pid for pid, (_, state) in selected.items() if state == "retained"}
        if family["sha256"] and files[str(post.relative_to(root))] != family["sha256"]:
            raise TwigError(
                f"{group}: post-filter checksum differs from the tree handoff"
            )
        counts, width = _coverage(post, retained)
    for pid, (assembly, state) in sorted(selected.items()):
        name = headers[pid]
        decision = placements[name]
        review = decision.get("frame_review", {})
        row = dict(
            orthogroup=group,
            protein_id=pid,
            assembly=assembly,
            flags=",".join(engine["flags"][name]),
            frame_route=review.get("route"),
            frame_reason=review.get("reason"),
            macse=review.get("macse"),
            markers=json.dumps(review["markers"], separators=(",", ":"))
            if "markers" in review
            else None,
            partial_codons_1based=",".join(
                map(str, review.get("partial_codons_1based", []))
            ),
            placed_by=decision["placed_by"],
            placement_reason=decision["reason"],
            **{k: decision.get(k) for k in _SCORES},
            family_status=status,
            family_coverage=family["coverage"],
            post_status=state,
            tree_eligible=int(pid in counts and family["coverage"] == "eligible"),
            engine_path=str(path.relative_to(root)),
        )
        if pid in counts:
            # Keep this warning independent of the pre-filter profile screen.
            # A retained member of a held family still has measurable coverage.
            called = counts[pid]
            row.update(
                callable_codons=called,
                alignment_codons=width,
                post_coverage=called / width,
                low_coverage=int(2 * called < width),
            )
        yield row


def _core_report(root, scratch):
    """Write one project-wide audit without altering the alignment or handoff."""
    root = root.resolve()
    total = reviewed = low = backbone = eligible = 0
    with (
        (scratch / "families.tsv").open() as families,
        (scratch / "core-audit.tsv").open("x", newline="") as out,
    ):
        writer = csv.DictWriter(
            out, fieldnames=_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for family in DictReader(families, delimiter="\t"):
            for row in _rows(root, family):
                writer.writerow(row)
                total += 1
                reviewed += bool(row["frame_route"])
                if row.get("low_coverage"):
                    low += 1
                    backbone += row["placed_by"] == "backbone"
                    eligible += row["tree_eligible"]
    logger.info(
        "Recorded {:,} core-first representatives and {:,} frame reassessments in core-audit.tsv.",
        total,
        reviewed,
    )
    if low:
        logger.warning(
            "Below 50% final codon coverage for {:,} retained sequences "
            "(core {:,}, additions {:,}, tree-eligible {:,}). "
            "Review low_coverage in core-audit.tsv. This warning does not remove sequences.",
            low,
            backbone,
            low - backbone,
            eligible,
        )
