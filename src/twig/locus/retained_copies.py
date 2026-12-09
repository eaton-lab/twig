"""Report overlapping retained transcripts across assembler parents in one voucher."""

import json
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.locus.annotation import _unique_fasta
from twig.locus.locus_summary import _write_table
from twig.seqlab.align_review import _rows
from twig.seqlab.family_workflow import _locked_path
from twig.seqlab.orthogroup_cds import GROUP_LABEL, _sha256
from twig.utils import TwigError

_REQUIRED = "family taxon pid parent parent_type source_contig post disposition gene protein aa_start aa_end aa_target_len"
_PAIR = "orthogroup taxon reference_gene reference_protein first_id second_id first_parent second_parent first_transcript second_transcript first_start first_end second_start second_end overlap_aa second_outside_aa second_overlap_fraction baseline_alignment_sha256".split()
_COPY = "orthogroup protein_id retained_copy_status retained_copy_decision retained_copy_reason baseline_alignment_sha256 evidence_reference".split()


def _pairs(rows, kinds):
    """Compare half-open coordinates only on the same reference protein."""
    groups = defaultdict(list)
    seen = set()
    retained = defaultdict(set)
    for r in rows:
        g, p, t = r["family"], r["pid"], r["taxon"]
        if not GROUP_LABEL.fullmatch(g) or not p or p in seen or t not in kinds:
            raise TwigError(f"Invalid placement identity: {g}/{t}/{p}")
        seen.add(p)
        if r["post"] != "retained":
            continue
        retained[g].add(p)
        if (
            kinds[t] != "transcriptome"
            or r["parent_type"] != "assembler"
            or r["disposition"] != "concordant_unique"
            or not all(r[k] for k in ("gene", "protein", "parent", "source_contig"))
        ):
            continue
        try:
            lo, hi, length = (
                int(r[k]) for k in ("aa_start", "aa_end", "aa_target_len")
            )
        except ValueError as exc:
            raise TwigError(f"{g}/{p}: invalid reference span") from exc
        if not 0 <= lo < hi <= length:
            raise TwigError(f"{g}/{p}: invalid reference span")
        groups[g, t, r["gene"], r["protein"]].append((hi - lo, p, lo, hi, length, r))

    pairs = []
    for (g, t, gene, protein), records in sorted(groups.items()):
        if len({rec[4] for rec in records}) != 1:
            raise TwigError(f"{g}/{protein}: inconsistent reference lengths")
        # Keep pairs independent. Shared placement can also arise from hidden paralogy.
        for a, b in combinations(sorted(records, key=lambda v: (-v[0], v[1])), 2):
            x, y = a[5], b[5]
            overlap = min(a[3], b[3]) - max(a[2], b[2])
            if (
                x["parent"] == y["parent"]
                or x["source_contig"] == y["source_contig"]
                or 10 * overlap < 9 * b[0]
            ):
                continue
            pairs.append(
                dict(
                    orthogroup=g,
                    taxon=t,
                    reference_gene=gene,
                    reference_protein=protein,
                    first_id=a[1],
                    second_id=b[1],
                    first_parent=x["parent"],
                    second_parent=y["parent"],
                    first_transcript=x["source_contig"],
                    second_transcript=y["source_contig"],
                    first_start=a[2],
                    first_end=a[3],
                    second_start=b[2],
                    second_end=b[3],
                    overlap_aa=overlap,
                    second_outside_aa=b[0] - overlap,
                    second_overlap_fraction=overlap / b[0],
                )
            )
    return pairs, retained, len(seen)


def _report(review: Path, output: Path) -> Path:
    """Bind the pair report and its per-copy handoff to the original baseline FASTAs."""
    root, out = review.resolve(), output.resolve()
    if out.exists():
        raise TwigError(f"Choose a new output directory: {out}")
    receipt = root / "review.json"
    rec = json.loads(receipt.read_text())
    if rec.get("status") != "completed" or "placements.tsv" not in rec.get("files", {}):
        raise TwigError(f"{receipt}: a completed external reference review is required")
    placements = _locked_path(root / "placements.tsv", rec["files"]["placements.tsv"])
    prep = _locked_path(Path(rec["prepared"]) / "prepare.json", rec["prepared_sha256"])
    base = Path(rec["baseline"]).resolve()
    _locked_path(base / "run.json", rec["baseline_sha256"])
    pairs, retained, n = _pairs(
        _rows(placements, _REQUIRED), json.loads(prep.read_text())["source_kind"]
    )
    pins = {}
    for g in sorted({p["orthogroup"] for p in pairs}):
        rel = f"twig-post/{g}/filtered.nt.fa"
        family = json.loads((base / "twig-post" / g / "family.json").read_text())
        path = _locked_path(base / rel, family["files"].get(rel))
        if {h.split()[0] for h, _ in _unique_fasta(path)} != retained[g]:
            raise TwigError(
                f"{g}: retained placements disagree with the baseline alignment"
            )
        pins[g] = family["files"][rel]
    copies = {}
    for p in pairs:
        g = p["orthogroup"]
        p["baseline_alignment_sha256"] = pins[g]
        for pid in (p["first_id"], p["second_id"]):
            copies[g, pid] = dict(
                orthogroup=g,
                protein_id=pid,
                retained_copy_status="overlapping_reference_span",
                retained_copy_decision="unresolved",
                retained_copy_reason="At least 90% of the shorter reference span overlaps.",
                baseline_alignment_sha256=pins[g],
                evidence_reference=str(out / "retained-copy-pairs.tsv"),
            )
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        work = Path(tmp) / "report"
        work.mkdir()
        _write_table(work / "retained-copy-pairs.tsv", pairs, _PAIR)
        _write_table(
            work / "copy-evidence.tsv", (copies[k] for k in sorted(copies)), _COPY
        )
        (work / "summary.json").write_text(
            json.dumps(
                dict(
                    rule="retained-assembler-parents-1",
                    status="completed",
                    reference_review=str(receipt),
                    reference_review_sha256=_sha256(receipt),
                    placements_sha256=_sha256(placements),
                    baseline=str(base),
                    baseline_alignment_sha256=pins,
                    families_reviewed=rec["families"],
                    placements=n,
                    retained=sum(map(len, retained.values())),
                    pairs=len(pairs),
                    flagged_copies=len(copies),
                    families_flagged=len(pins),
                    family_taxon_combinations=len(
                        {(p["orthogroup"], p["taxon"]) for p in pairs}
                    ),
                    files={f.name: _sha256(f) for f in sorted(work.iterdir())},
                ),
                indent=2,
            )
            + "\n"
        )
        work.rename(out)
    print(
        f"[locus-revise] Reviewed saved placements for {rec['families']} families. "
        f"Found {len(pairs)} overlapping pairs. See {out / 'retained-copy-pairs.tsv'}. "
        "This report reuses existing alignments.",
        file=sys.stderr,
    )
    return out
