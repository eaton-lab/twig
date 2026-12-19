"""Present advisory terminal intervals on the original CDS coordinate system."""

import sqlite3
from contextlib import ExitStack, closing
from pathlib import Path

from twig.locus.annotation import _unique_fasta
from twig.review.junctions import _splice_counts
from twig.review.pins import _inside, _json, _pin
from twig.seqlab.fragment_coordinates import _open_index, _project_fragments
from twig.utils import TwigError


def _coding_end(seq, kind, a, b):
    if not seq:
        return None
    # Only the annotated input frame was used by homolog-blocks. A codon at
    # the edge is an observation, not proof of translation initiation or loss.
    edge = b if kind == "left" else a
    lo, hi = max(0, a - 6), min(len(seq), b + 9)
    evidence = {
        "first": seq[:3],
        "last": seq[-3:] if len(seq) % 3 == 0 else None,
        "trailing_bases": len(seq) % 3,
        "stops": [],
        "boundary_starts": [],
    }
    for i in range(((lo + 2) // 3) * 3, hi - 2, 3):
        codon = seq[i : i + 3]
        if codon in {"TGA", "TAA", "TAG"}:
            evidence["stops"].append([i, codon])
        elif codon == "ATG" and abs(i - edge) <= 6:
            evidence["boundary_starts"].append(i)
    return evidence


def _terminal_evidence(root, receipt, copies, pins, *, detail, junctions=None):
    files = receipt["files"]
    sources = [
        k
        for k in files
        if Path(k).name.endswith(".homolog-blocks.json") and ".provenance/" not in k
    ]
    if not sources:
        return None
    if len(sources) != 1:
        raise TwigError("Ambiguous homolog-blocks evidence in family receipt")
    key = sources[0]
    blob = _json(_pin(_inside(root, key), pins, files[key]))
    if blob.get("coordinates") != "zero-based, half-open input CDS":
        raise TwigError("Unrecognized terminal interval coordinate system")
    entries = {}
    for header, row in blob["sequences"].items():
        pid = header.split()[0]
        if row.get("terminal_review_intervals"):
            if pid not in copies or pid in entries:
                raise TwigError(
                    f"Terminal interval disagrees with copy inventory: {pid}"
                )
            entries[pid] = row
    if not detail or not entries:
        return {pid: [] for pid in entries}
    originals = {}
    for key, sha in files.items():
        if Path(key).name == "inputs.json":
            path = _json(_pin(_inside(root, key), pins, sha))["cds"]
            originals = {
                name.split()[0]: s.upper().replace("U", "T")
                for name, s in _unique_fasta(
                    _pin(path, pins, receipt["inputs"]["cds_sha256"])
                )
                if name.split()[0] in entries
            }
    ref = blob.get("external_reference")
    result = {}
    with ExitStack() as stack:
        db = (
            stack.enter_context(
                closing(
                    sqlite3.connect(junctions.resolve().as_uri() + "?mode=ro", uri=True)
                )
            )
            if junctions
            else None
        )
        coord_db = None
        for pid, row in entries.items():
            seq = originals.get(pid)
            assembly = copies[pid]["assembly"]
            genome = (
                blob.get("sample_references", {}).get(assembly, {}).get("genome") or {}
            ).get("sha256")
            details = {
                (x["kind"], *x["interval"]): x
                for x in row.get("fragment_review", [])
                if x["kind"] in ("left", "right")
            }
            intervals = []
            for a, b in row["terminal_review_intervals"]:
                if not 0 <= a < b or seq is not None and b > len(seq):
                    raise TwigError(f"Invalid terminal coordinates for {pid}")
                side = "left" if a == 0 else "right"
                rec = details.get((side, a, b), {})
                own = rec.get("own_genome", {})
                # Older receipts have exact projections but omit the adjoining
                # intron. Recover it only from their checksum-bound validation.
                if (
                    db is not None
                    and seq
                    and own.get("status") == "verified_genomic_sequence"
                    and "terminal_intron" not in own
                    and (pin := blob.get("validated_coordinates"))
                ):
                    prepared = Path(_json(root / "run.json")["signature"]["prepared"])
                    if (prepared / pin["path"]).is_file():
                        if coord_db is None:
                            coord_db = stack.enter_context(
                                closing(_open_index(prepared, pin))
                            )
                        copy = dict(kind=side, interval=[a, b])
                        _project_fragments(coord_db, assembly, pid, seq, [copy])
                        own = copy["own_genome"]
                intervals.append(
                    dict(
                        side=side,
                        start=a,
                        end=b,
                        decision=rec.get("decision"),
                        reason=rec.get("reason"),
                        proposal=rec.get("proposed_mask"),
                        applied=bool(rec.get("applied")),
                        coding=_coding_end(seq, side, a, b),
                        genome=own,
                        splice=_splice_counts(db, assembly, genome, own),
                        reference=dict(
                            assembly=ref["assembly"],
                            covered_nt=sum(
                                max(0, min(b, y) - max(a, x))
                                for x, y in row["reference"]
                            ),
                            supporting=[
                                hit[1]
                                for hit in rec.get("supported_hits", [])
                                if hit[3] == "reference"
                            ],
                            partial=[
                                hit[1]
                                for hit in rec.get("partial_or_domain_hits", [])
                                if hit[3] == "reference"
                            ],
                            ending=[
                                hit[1]
                                for hit in rec.get("reference_end_or_skip_hits", [])
                            ],
                        )
                        if ref and "reference" in row
                        else None,
                    )
                )
            result[pid] = intervals
    return result
