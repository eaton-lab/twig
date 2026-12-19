"""Apply explicit family reviews to the tree handoff and reconcile actual FASTA tips."""

import csv
import json
import shutil
from argparse import Namespace
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.locus.alignment_evidence import _alignment_attempt
from twig.seqlab.align_cds import _profile_records
from twig.seqlab.orthogroup_cds import GROUP_LABEL
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader


def _rows(path, required):
    with path.open(newline="") as stream:
        reader = DictReader(stream, delimiter="\t")
        columns = reader.fieldnames or []
        if len(set(columns)) != len(columns) or not set(required.split()) <= set(
            columns
        ):
            raise TwigError(f"{path}: expected columns {required}")
        for row in reader:
            if None in row or None in row.values():
                raise TwigError(f"{path}:{reader.line_num}: malformed TSV row")
            yield row


def _index(rows, key):
    result = {}
    for row in rows:
        name = row[key]
        if (
            not name
            or name in result
            or (key == "orthogroup" and not GROUP_LABEL.fullmatch(name))
        ):
            raise TwigError(f"Invalid or duplicate {key}: {name!r}")
        result[name] = row
    return result


def _checked(path, sha):
    if not path.is_file() or digest_file(path) != sha:
        raise TwigError(f"Missing or modified alignment: {path}")
    return path


def _rescue(path, copies):
    receipt = json.loads(path.read_text())
    base = _checked(path.parent / receipt["baseline"], receipt["baseline_sha256"])
    base_ids = set(_profile_records(base, aligned=True))
    rows = _index(
        _rows(
            path.with_name("copies.tsv"),
            "sequence_id baseline_retained trial_retained model_status evidence_reference",
        ),
        "sequence_id",
    )
    if base_ids != {n for n, r in rows.items() if r["baseline_retained"] == "True"}:
        raise TwigError(f"{path}: baseline copies disagree with rescue records")
    if copies and not rows.keys() <= copies.keys():
        raise TwigError(f"{path}: rescue copies are absent from the alignment project")
    alt = None
    if receipt.get("alternative"):
        alt = _checked(
            path.parent / receipt["alternative"], receipt["alternative_sha256"]
        )
        if set(_profile_records(alt, aligned=True)) != {
            n for n, r in rows.items() if r["trial_retained"] == "True"
        }:
            raise TwigError(f"{path}: alternative copies disagree with rescue records")
    for n, r in rows.items():
        copy = copies.setdefault(n, {})
        copy.setdefault("baseline_status", "retained" if n in base_ids else "excluded")
        copy.update(
            model_status=r["model_status"],
            evidence_reference=r["evidence_reference"],
            candidate_role=r.get("role", ""),
            placement_status=r.get("placement_status", ""),
            candidate_included=r["trial_retained"] if alt else "unassessed",
        )
    return base, alt, receipt["status"]


def _revision_snapshots(trial):
    directory = Path(trial["execution_directory"])
    runs = _alignment_attempt(
        trial["alignment_attempt"], directory, lambda path, role: str(path)
    )
    last = runs[-1]
    if runs[0]["manifest"]["workflow"] != "align_pre":
        raise TwigError(f"{directory}: missing original pre-alignment input")
    if (
        last["manifest"]["workflow"] != "align_post"
        or last["manifest"]["status"] != "completed"
    ):
        return runs[0]["snapshots"][0], None
    final = [s for s in last["snapshots"] if s["stage"] == "final_export"]
    if len(final) != 1:
        raise TwigError(f"{directory}: expected one verified final alignment")
    return runs[0]["snapshots"][0], Path(last["root"]) / final[0]["artifact"]


def _revision(path, trial_id, copies):
    # Bind a trial to its own original-control alignment, even in multi-family runs.
    controls = {}
    selected = None
    for line in path.read_text().splitlines():
        r = json.loads(line)
        if r["trial_id"] == trial_id:
            if selected is not None:
                raise TwigError(f"Repeated revision trial {trial_id}")
            selected = r
        if (
            r["proposal"]["kind"] == "original"
            and r.get("coverage_override") is None
            and r.get("mem_length_override") is None
        ):
            if r["case_id"] in controls:
                raise TwigError("Ambiguous original control")
            controls[r["case_id"]] = r
    if selected is None or selected["case_id"] not in controls:
        raise TwigError(f"{path}: missing revision trial or control for {trial_id}")
    control = controls[selected["case_id"]]
    original, base = _revision_snapshots(control)
    revised, alt = _revision_snapshots(selected)
    inputs = path.with_name("inputs.jsonl")
    with inputs.open() as stream:
        cases = [
            r
            for line in stream
            if (r := json.loads(line))["case"]["case_id"] == selected["case_id"]
        ]
    if len(cases) != 1:
        raise TwigError(f"{path}: ambiguous or missing revision case binding")
    item = cases[0]
    case = item["case"]
    target = case["alignment_header"]
    ids = original["records"]
    if (
        target not in ids
        or ids[target] != control["proposal"]["sequence"]
        or revised["records"] != (ids | {target: selected["proposal"]["sequence"]})
    ):
        raise TwigError(
            f"{path}: trial does not match its original family and proposed copy"
        )
    # Locus evidence binds full headers, while tree tips and project rosters
    # use FASTA tokens. Reject a many-to-one conversion before joining them.
    tokens = [header.split()[0] for header in ids]
    if len(set(tokens)) != len(tokens):
        raise TwigError(f"{path}: ambiguous tree tip IDs in revision input")
    if copies and set(tokens) != copies.keys():
        raise TwigError(f"{path}: revision roster differs from alignment project")
    source_sha = case["input_sha256"]
    copy = copies.setdefault(target.split()[0], {})
    copy.update(
        model_status=item["record"].get("model_integrity", ""),
        evidence_reference=str(inputs),
    )
    if (item.get("context") or {}).get("priority_interior_lesions"):
        copy["disruption_status"] = "candidate_disruption"
    kept = set(_profile_records(base, aligned=True)) if base else set()
    alternative_ids = set(_profile_records(alt, aligned=True)) if alt else set()
    for n in tokens:
        copy = copies.setdefault(n, {})
        copy["candidate_included"] = n in alternative_ids if alt else "unassessed"
        copy.setdefault(
            "baseline_status",
            "retained" if n in kept else "excluded" if base else "unassessed",
        )
    return base, alt, selected["decision"], source_sha


def _family(g, archive, review, copies, align, review_dir, annotations, root, writers):
    choice = review.get(
        "decision", "baseline" if archive.get("coverage") == "eligible" else "hold"
    )
    reason = review.get(
        "reason",
        "default_passed_coverage"
        if choice == "baseline"
        else archive.get("coverage", "unassessed"),
    )
    if choice not in {"baseline", "alternative", "hold"} or not reason.strip():
        raise TwigError(f"{g}: expected baseline, alternative, or hold and a reason")
    source = review.get("evidence", "")
    trial = review.get("trial_id", "")
    base = alt = None
    status = ""
    sha = archive.get("sha256", "")
    if archive.get("selected_alignment"):
        base = (align / archive["selected_alignment"]).resolve()
        if not base.is_relative_to(align):
            raise TwigError(f"{g}: selected alignment is outside its project")
        _checked(base, sha)
        if set(_profile_records(base, aligned=True)) != {
            n for n, c in copies.items() if c["baseline_status"] == "retained"
        }:
            raise TwigError(f"{g}: baseline FASTA and retained copy IDs differ")
    if source:
        evidence = (review_dir / source).resolve()
        source = str(evidence)
        if trial:
            other, alt, status, input_sha = _revision(evidence, trial, copies)
            if align:
                receipt = json.loads(
                    (align / "twig-post" / g / "family.json").read_text()
                )
                if receipt["inputs"]["cds_sha256"] != input_sha:
                    raise TwigError(f"{g}: revision belongs to a different input")
        else:
            other, alt, status = _rescue(evidence, copies)
        if base and (not other or digest_file(other) != sha):
            raise TwigError(f"{g}: review baseline differs from project")
        if align and not base and other and not trial:
            # Below-coverage families have no selected_alignment in families.tsv.
            receipt = json.loads((align / "twig-post" / g / "family.json").read_text())
            if digest_file(other) not in {
                v for k, v in receipt["files"].items() if k.endswith("/filtered.nt.fa")
            }:
                raise TwigError(f"{g}: rescue baseline differs from project")
        base = base or other
    elif trial or not archive:
        raise TwigError(f"{g}: missing family evidence")
    selected = (
        base if choice == "baseline" else alt if choice == "alternative" else None
    )
    selected_sha = ""
    dest = ""
    tips = set()
    if choice != "hold":
        if not selected:
            raise TwigError(f"{g}: no completed {choice} alignment")
        selected_sha = digest_file(selected)
        approved = review.get("alignment_sha256", "")
        if (choice == "alternative" or approved) and approved != selected_sha:
            raise TwigError(
                f"{g}: reviewed alignment SHA-256 must match the selected file"
            )
        dest = f"gene-trees/alignments/{g}.nt.fa"
        shutil.copyfile(selected, root / dest)
        _checked(root / dest, selected_sha)
        tips = set(_profile_records(root / dest, aligned=True))
        if not tips <= copies.keys():
            raise TwigError(
                f"{g}: selected FASTA has copies absent from the source evidence"
            )
        writers[0].writerow([g, dest, selected_sha, choice])
    elif review.get("alignment_sha256"):
        raise TwigError(f"{g}: a held family has no selected alignment")
    writers[1].writerow(
        [
            g,
            choice,
            reason,
            status,
            source,
            trial,
            str(base or ""),
            str(selected or ""),
            dest,
            selected_sha,
        ]
    )
    if annotations.keys() - copies.keys():
        raise TwigError(f"{g}: copy evidence refers to an unknown protein")
    baseline_pin = sha or (digest_file(base) if base and annotations else "")
    if (
        not base
        and align
        and any(r.get("retained_copy_status") for r in annotations.values())
    ):
        rel = f"twig-post/{g}/filtered.nt.fa"
        receipt = json.loads((align / "twig-post" / g / "family.json").read_text())
        baseline_pin = receipt["files"].get(rel)
        _checked(align / rel, baseline_pin)
    for n, c in copies.items():
        a = annotations.get(n, {})
        status = a.get("retained_copy_status", "")
        copy_decision = a.get("retained_copy_decision", "")
        copy_reason = a.get("retained_copy_reason", "")
        if any((status, copy_decision, copy_reason)) and (
            not status.strip()
            or copy_decision not in {"unresolved", "keep", "sensitivity_only"}
            or not copy_reason.strip()
            or not baseline_pin
            or a.get("baseline_alignment_sha256") != baseline_pin
            or c.get("baseline_status") != "retained"
        ):
            raise TwigError(f"{g}/{n}: incomplete or stale retained-copy assessment")
        eligibility = a.get("selection_eligibility") or "unassessed"
        if eligibility not in {"eligible", "ineligible", "unassessed"}:
            raise TwigError(f"{g}/{n}: invalid selection assessment")
        if eligibility != "unassessed" and (
            not selected_sha
            or a.get("alignment_sha256") != selected_sha
            or (eligibility == "eligible" and n not in tips)
        ):
            raise TwigError(
                f"{g}/{n}: selection assessment incompatible with chosen alignment"
            )
        writers[2].writerow(
            [
                g,
                n,
                c.get("assembly") or n.split("__")[0].split("|")[0],
                c.get("pretrim_status", "unassessed"),
                c.get("baseline_status", "unassessed"),
                c.get("candidate_role", ""),
                c.get("placement_status", ""),
                c.get("candidate_included", "unassessed"),
                choice,
                n in tips,
                selected_sha,
                c.get("model_status", ""),
                a.get("disruption_status")
                or c.get("disruption_status")
                or (
                    "reported_disruption"
                    if c.get("model_status") == "disrupted"
                    else "unassessed"
                ),
                eligibility,
                c.get("evidence_reference", ""),
                a.get("evidence_reference", ""),
                status,
                copy_decision,
                copy_reason,
            ]
        )


def run_align_review(args: Namespace) -> Path:
    """Publish reviewed tree inputs and copy-level biological assessments.

    Args
    ----
    args : Namespace
        Family reviews TSV, optional align project and copy assessments, and new output directory.

    Returns
    -------
    Path
        Reviewed output directory containing the tree manifest, decisions and copy table.

    Raises
    ------
    TwigError
        If a decision, evidence binding, alignment checksum, or FASTA identity is invalid.
    OSError
        If input evidence cannot be read or outputs cannot be published.
    """
    if getattr(args, "write_exceptions", False) or getattr(args, "exceptions", None):
        from twig.seqlab.review_exceptions import _run_exceptions

        return _run_exceptions(args)
    if any(
        getattr(args, key, None)
        for key in ("retained_copy_review", "candidates", "flag_family")
    ):
        raise TwigError(
            "Exception evidence and family nominations require twig review worksheet"
        )
    return _export_review(args)


def _export_review(args):
    """Publish the checked family and copy decisions used by both CLI modes."""
    out = args.output.resolve()
    if out.exists():
        raise TwigError(f"Choose a new output directory: {out}")
    align = args.align.resolve() if args.align else None
    reviews = _index(_rows(args.reviews, "orthogroup decision reason"), "orthogroup")
    families = (
        _index(
            _rows(
                align / "families.tsv", "orthogroup coverage selected_alignment sha256"
            ),
            "orthogroup",
        )
        if align
        else reviews
    )
    if not families or reviews.keys() - families.keys():
        raise TwigError("Empty family set or reviews outside the alignment project")
    copies = defaultdict(dict)
    if align:
        for r in _rows(align / "copies.tsv", "orthogroup protein_id baseline_status"):
            g, n = r["orthogroup"], r["protein_id"]
            if g not in families or n in copies[g] or not n:
                raise TwigError(f"Invalid copy in align project: {g}/{n}")
            copies[g][n] = r
    annotations = defaultdict(dict)
    if args.copy_evidence:
        for r in _rows(args.copy_evidence, "orthogroup protein_id evidence_reference"):
            g, n = r["orthogroup"], r["protein_id"]
            if (
                g not in families
                or n in annotations[g]
                or not r["evidence_reference"].strip()
            ):
                raise TwigError(f"Invalid copy assessment: {g}/{n}")
            annotations[g][n] = r
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        root = Path(tmp) / "review"
        (root / "gene-trees/alignments").mkdir(parents=True)
        with ExitStack() as stack:
            tables = [
                (
                    "gene-trees/input-manifest.tsv",
                    "orthogroup alignment_from_project_root sha256 decision",
                ),
                (
                    "families.tsv",
                    "orthogroup decision reason candidate_status evidence trial_id baseline_alignment selected_source selected_alignment sha256",
                ),
                (
                    "copies.tsv",
                    "orthogroup protein_id assembly pretrim_status baseline_status candidate_role placement_status candidate_included decision tree_included alignment_sha256 model_status disruption_status selection_eligibility model_evidence review_evidence retained_copy_status retained_copy_decision retained_copy_reason",
                ),
            ]
            writers = []
            for filename, header in tables:
                writer = csv.writer(
                    stack.enter_context((root / filename).open("x", newline="")),
                    delimiter="\t",
                    lineterminator="\n",
                )
                writer.writerow(header.split())
                writers.append(writer)
            for g in families:
                _family(
                    g,
                    families[g] if align else {},
                    reviews.get(g, {}),
                    copies[g],
                    align,
                    args.reviews.resolve().parent,
                    annotations[g],
                    root,
                    writers,
                )
        provenance_files = {
            args.reviews.resolve(),
            *(
                p.resolve()
                for p in [
                    args.copy_evidence,
                    align / "families.tsv" if align else None,
                    align / "copies.tsv" if align else None,
                ]
                if p
            ),
        }
        for review in reviews.values():
            if review.get("evidence"):
                evidence = (
                    args.reviews.resolve().parent / review["evidence"]
                ).resolve()
                provenance_files.update(
                    [
                        evidence,
                        evidence.with_name(
                            "inputs.jsonl" if review.get("trial_id") else "copies.tsv"
                        ),
                    ]
                )
        shutil.copyfile(args.reviews, root / "reviews.tsv")
        if args.copy_evidence:
            shutil.copyfile(args.copy_evidence, root / "copy-evidence.tsv")
        (root / "review.json").write_text(
            json.dumps(
                {str(p.resolve()): digest_file(p) for p in sorted(provenance_files)},
                indent=2,
            )
            + "\n"
        )
        root.rename(out)
    return out
