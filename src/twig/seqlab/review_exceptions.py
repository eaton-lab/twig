"""Issue and apply editable family and copy exceptions to a frozen alignment project."""

import json
import shutil
from argparse import Namespace
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.locus.locus_summary import _write_table
from twig.seqlab.align_cds import _profile_records
from twig.seqlab.align_review import (
    _checked,
    _export_review,
    _index,
    _rescue,
    _revision,
    _rows,
)
from twig.seqlab.worksheet_screen import _alignment_nominations, _corset_nominations
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_FIELDS = (
    "orthogroup protein_id proposed_action decision reason trigger assembly peer_id "
    "peer_count reference_protein overlap_aa shorter_span_aa callable_bases shared_callable "
    "differing_bases copy_only_callable baseline_alignment_sha256 candidate_alignment_sha256 "
    "evidence_note evidence trial_id"
).split()
_FAMILY = "orthogroup decision reason evidence trial_id alignment_sha256".split()
_COPY = (
    "orthogroup protein_id retained_copy_status retained_copy_decision retained_copy_reason "
    "baseline_alignment_sha256 evidence_reference"
).split()


def _baseline(align, group, family):
    """Read the selected baseline or recover the filtered FASTA pin for a held family."""
    rel = family["selected_alignment"]
    pin = family["sha256"]
    if not rel:
        rel = f"twig-post/{group}/filtered.nt.fa"
        receipt = align / "twig-post" / group / "family.json"
        if not receipt.is_file():
            return None, ""
        pin = json.loads(receipt.read_text())["files"].get(rel)
        if not pin:
            return None, ""
    path = (align / rel).resolve()
    if not path.is_relative_to(align):
        raise TwigError(f"{group}: baseline outside alignment project")
    return _checked(path, pin), pin


def _pair_rows(report, align, families, pins):
    if not report:
        return {}
    receipt = report / "summary.json"
    pins[receipt] = digest_file(receipt)
    summary = json.loads(receipt.read_text())
    path = report / "retained-copy-pairs.tsv"
    if summary.get("status") != "completed":
        raise TwigError(f"{report}: incomplete retained-copy screen")
    # An empty or partly overlapping report must still come from this alignment run.
    parent = Path(summary["reference_review"])
    pins[parent] = summary["reference_review_sha256"]
    review = json.loads(_checked(parent, pins[parent]).read_text())
    pins[align / "run.json"] = review["baseline_sha256"]
    _checked(align / "run.json", review["baseline_sha256"])
    pins[path] = summary["files"][path.name]
    _checked(path, pins[path])
    pairs = defaultdict(lambda: defaultdict(list))
    required = "orthogroup assembly first_id second_id first_start first_end second_start second_end reference_protein overlap_aa baseline_alignment_sha256"
    for row in _rows(path, required):
        group = row["orthogroup"]
        if group not in families:
            raise TwigError(f"{group}: pair outside alignment project")
        for current, peer in (("first_id", "second_id"), ("second_id", "first_id")):
            pairs[group][row[current]].append((row[peer], row))
    return pairs


def _copy_rows(group, pairs, records, roster, pin, source):
    """Show the largest shared reference span and keep a link to every other peer."""
    for pid, peers in sorted(pairs.items()):
        for peer, pair in peers:
            if (
                pair["baseline_alignment_sha256"] != pin
                or pid not in records
                or peer not in records
                or roster.get(pid) != pair["assembly"]
                or roster.get(peer) != pair["assembly"]
            ):
                raise TwigError(
                    f"{group}/{pid}: retained pair disagrees with baseline or assembly"
                )
        peer, row = min(peers, key=lambda v: (-int(v[1]["overlap_aa"]), v[0]))
        shared = different = only = 0
        for a, b in zip(records[pid], records[peer], strict=True):
            if a in "ACGT":
                if b in "ACGT":
                    shared += 1
                    different += a != b
                else:
                    only += 1
        yield dict(
            orthogroup=group,
            protein_id=pid,
            proposed_action="unresolved",
            trigger="overlapping_reference_span",
            assembly=row["assembly"],
            peer_id=peer,
            peer_count=len(peers),
            reference_protein=row["reference_protein"],
            overlap_aa=row["overlap_aa"],
            shorter_span_aa=min(
                int(row[f"{side}_end"]) - int(row[f"{side}_start"])
                for side in ("first", "second")
            ),
            callable_bases=shared + only,
            shared_callable=shared,
            differing_bases=different,
            copy_only_callable=only,
            baseline_alignment_sha256=pin,
            evidence=str(source),
        )


def _flagged_rows(
    group, pairs, assessments, records, roster, pin, pair_source, advisories
):
    """Combine independent per-copy assessments and overlap observations by exact ID."""
    rows = {
        r["protein_id"]: r
        for r in _copy_rows(group, pairs, records, roster, pin, pair_source)
    }
    for pid, item in assessments.items():
        if (
            pid not in records
            or pid not in roster
            or item["baseline_alignment_sha256"] != pin
        ):
            raise TwigError(
                f"{group}/{pid}: assessment does not match a retained baseline copy"
            )
        row = rows.setdefault(
            pid,
            dict(
                orthogroup=group,
                protein_id=pid,
                assembly=roster[pid],
                callable_bases=sum(base in "ACGT" for base in records[pid]),
                baseline_alignment_sha256=pin,
            ),
        )
        sources = dict.fromkeys(
            filter(None, (row.get("evidence"), item["evidence_reference"]))
        )
        row.update(
            proposed_action=item["retained_copy_decision"],
            trigger=item["retained_copy_status"],
            evidence_note=item["retained_copy_reason"],
            evidence=" | ".join(sources),
        )
    # An advisory never supersedes a supplied copy assessment or pair decision.
    for trigger, pid, note, source in advisories:
        row = rows.setdefault(
            pid,
            dict(
                orthogroup=group,
                protein_id=pid,
                assembly=roster[pid],
                callable_bases=sum(base in "ACGT" for base in records[pid]),
                baseline_alignment_sha256=pin,
                proposed_action="keep",
            ),
        )
        for field, value, separator in (
            ("trigger", trigger, ";"),
            ("evidence_note", note, " · "),
            ("evidence", str(source), " | "),
        ):
            prior = row.get(field, "")
            if value not in prior.split(separator):
                row[field] = separator.join(filter(None, (prior, value)))
    return [rows[k] for k in sorted(rows)]


def _review_advisories(align, group, records, roster, baseline, pins):
    """Read the exact parent table archived by align-pre, including on resumed runs."""
    yield from (
        ("alignment_only_nomination", pid, note, baseline)
        for pid, note in _alignment_nominations(records, roster).items()
    )
    if records and (path := _archived_parent_file(align, group, pins)):
        for pid, note in _corset_nominations(records, roster, path).items():
            yield "trinity_corset_disagreement", pid, note, path


def _archived_parent_file(align, group, pins):
    """Locate the exact parent assignments used for the successful alignment attempt."""
    receipt = align / "twig-post" / group / "family.json"
    if not receipt.is_file():
        return None
    family = json.loads(receipt.read_text())
    expected = family.get("inputs", {}).get("parent_sha256")
    if not expected:
        return None
    # Locate the pinned input by content. A retried family may live under attempts/.
    for name, sha in family["files"].items():
        path = (align / name).resolve()
        if sha == expected and path.parent.parent.name == "pre.nt.fa.provenance":
            if not path.is_relative_to(align):
                raise TwigError(
                    f"{group}: archived parent map outside alignment project"
                )
            pins[receipt] = digest_file(receipt)
            pins[path] = expected
            return _checked(path, expected)
    raise TwigError(f"{group}: missing archived isoform parent map for review")


def _candidate(group, item, align, base_pin, roster, pins):
    """Bind one nominated trial to the family's original control before showing it."""
    evidence = Path(item["evidence"])
    pins[evidence] = digest_file(evidence)
    trial = item.get("trial_id", "")
    # Validate the trial against the existing roster without altering baseline records.
    copies = {pid: {} for pid in roster}
    if trial:
        base, alt, status, cds_pin = _revision(evidence, trial, copies)
        receipt = json.loads((align / "twig-post" / group / "family.json").read_text())
        if receipt["inputs"]["cds_sha256"] != cds_pin:
            raise TwigError(f"{group}: trial belongs to another family input")
        companion = evidence.with_name("inputs.jsonl")
    else:
        base, alt, status = _rescue(evidence, copies)
        companion = evidence.with_name("copies.tsv")
    pins[companion] = digest_file(companion)
    if digest_file(base) != base_pin:
        raise TwigError(f"{group}: candidate control differs from baseline")
    return dict(
        evidence=str(evidence),
        trial_id=trial,
        candidate_alignment_sha256=digest_file(alt) if alt else "",
    ), status


def _issue(args, align, out):
    families_file, copies_file = align / "families.tsv", align / "copies.tsv"
    families = _index(
        _rows(families_file, "orthogroup coverage selected_alignment sha256"),
        "orthogroup",
    )
    if not families:
        raise TwigError("Empty family set")
    roster = defaultdict(dict)
    for copy in _rows(copies_file, "orthogroup protein_id baseline_status"):
        group, pid = copy["orthogroup"], copy["protein_id"]
        if group not in families or not pid or pid in roster[group]:
            raise TwigError(f"Invalid copy in align project: {group}/{pid}")
        roster[group][pid] = copy.get("assembly") or pid.split("__")[0].split("|")[0]
    pins = {p: digest_file(p) for p in (families_file, copies_file)}
    report = args.retained_copy_review.resolve() if args.retained_copy_review else None
    pairs = _pair_rows(report, align, families, pins)
    assessments = defaultdict(dict)
    if args.copy_evidence:
        path = args.copy_evidence.resolve()
        pins[path] = digest_file(path)
        for item in _rows(path, " ".join(_COPY)):
            group, pid = item["orthogroup"], item["protein_id"]
            if (
                group not in families
                or pid in assessments[group]
                or not all(item[k].strip() for k in _COPY)
                or item["retained_copy_decision"]
                not in {"keep", "unresolved", "sensitivity_only"}
                or item.get("selection_eligibility", "") not in {"", "unassessed"}
                or item.get("disruption_status", "") not in {"", "unassessed"}
            ):
                raise TwigError(
                    f"{group}/{pid}: expected a unique retained-copy assessment; use --reviews for selection/disruption assessments"
                )
            assessments[group][pid] = item
    nominated = set(args.flag_family or [])
    candidates = {}
    if args.candidates:
        path = args.candidates.resolve()
        pins[path] = digest_file(path)
        candidates = _index(_rows(path, "orthogroup evidence"), "orthogroup")
        for item in candidates.values():
            if not item["evidence"]:
                raise TwigError("Missing candidate evidence path")
            item["evidence"] = str((path.parent / item["evidence"]).resolve())
    if (nominated | candidates.keys()) - families.keys():
        raise TwigError("Unknown family in exception nominations")
    rows, ledger = [], []
    for group, family in families.items():
        base, pin = _baseline(align, group, family)
        records = _profile_records(base, aligned=True) if base else {}
        advisories = list(
            _review_advisories(align, group, records, roster[group], base, pins)
        )
        issues = list(dict.fromkeys(trigger for trigger, *_ in advisories))
        default = "baseline" if family["coverage"] == "eligible" else "hold"
        if default == "hold":
            issues.append(family["coverage"] or "unassessed")
        if group in nominated:
            issues.append("reviewer_nominated")
        if group in pairs:
            issues.append("overlapping_reference_span")
        if group in assessments:
            issues.append("copy_assessment")
        if group in candidates:
            issues.append("candidate_trial")
        ledger.append(
            dict(
                orthogroup=group,
                default_decision=default,
                routing="review" if issues else "automatic",
                trigger=";".join(issues),
                screened_copies=len(records),
                flagged_copies=len(
                    pairs.get(group, {}).keys()
                    | assessments.get(group, {}).keys()
                    | {pid for _, pid, _, _ in advisories}
                ),
            )
        )
        if not issues:
            continue
        context = {}
        if group in candidates:
            context, status = _candidate(
                group, candidates[group], align, pin, roster[group], pins
            )
            issues.append(status)
        rows.append(
            dict(
                orthogroup=group,
                proposed_action=default,
                trigger=";".join(issues),
                baseline_alignment_sha256=pin,
                **context,
            )
        )
        if group in pairs or group in assessments or advisories:
            if not base:
                raise TwigError(f"{group}: no baseline for retained copies")
            rows.extend(
                _flagged_rows(
                    group,
                    pairs.get(group, {}),
                    assessments.get(group, {}),
                    records,
                    roster[group],
                    pin,
                    report / "retained-copy-pairs.tsv" if report else None,
                    advisories,
                )
            )
    # Snapshot the issued cells so edits and dropped flags can be distinguished on replay.
    rows = [{k: str(row.get(k, "")) for k in _FIELDS} for row in rows]
    _write_table(out / "exceptions.tsv", rows, _FIELDS)
    _write_table(
        out / "family-status.tsv",
        ledger,
        "orthogroup routing default_decision trigger flagged_copies screened_copies".split(),
    )
    receipt = dict(
        schema="twig-align-exceptions-1",
        alignment_screen="codon-peers-v1-standard-code",
        project={p.name: pins.pop(p) for p in (families_file, copies_file)},
        sources={str(p): v for p, v in pins.items()},
        rows=rows,
    )
    (out / "issued.json").write_text(json.dumps(receipt, indent=2) + "\n")


def _decode(path, align):
    receipt = path.with_name("issued.json")
    issued = json.loads(receipt.read_text())
    if issued.get("schema") != "twig-align-exceptions-1":
        raise TwigError(f"{receipt}: unrecognized exception table")
    for name in ("families.tsv", "copies.tsv"):
        _checked(align / name, issued["project"][name])
    for source, pin in issued["sources"].items():
        _checked(Path(source), pin)
    expected = {(r["orthogroup"], r["protein_id"]): r for r in issued["rows"]}
    families, copies = [], []
    for row in _rows(path, " ".join(_FIELDS)):
        key = row["orthogroup"], row["protein_id"]
        orig = expected.pop(key, None)
        if orig is None or any(
            (k not in orig or row[k] != orig[k])
            for k in row
            if k not in ("decision", "reason")
        ):
            raise TwigError(f"{path}: unknown, repeated or modified exception {key}")
        decision, reason = row["decision"].strip(), row["reason"].strip()
        if bool(decision) != bool(reason):
            raise TwigError(
                f"{key}: enter both decision and reason, or leave both blank"
            )
        chosen = decision or row["proposed_action"]
        if key[1]:
            if chosen not in {"keep", "unresolved", "sensitivity_only"}:
                raise TwigError(
                    f"{key}: expected keep, unresolved, or sensitivity_only"
                )
            copies.append(
                dict(
                    orthogroup=key[0],
                    protein_id=key[1],
                    retained_copy_status=row["trigger"],
                    retained_copy_decision=chosen,
                    retained_copy_reason=reason
                    or row["evidence_note"]
                    or "Overlapping reference span; origin unassessed.",
                    baseline_alignment_sha256=row["baseline_alignment_sha256"],
                    evidence_reference=row["evidence"],
                )
            )
        else:
            if chosen not in {"baseline", "alternative", "hold"}:
                raise TwigError(f"{key}: expected baseline, alternative, or hold")
            if chosen == "alternative" and not row["candidate_alignment_sha256"]:
                raise TwigError(f"{key}: no verified candidate alignment")
            if not decision and not row["evidence"]:
                continue  # Let the normal coverage rule choose and record its own reason.
            families.append(
                dict(
                    orthogroup=key[0],
                    decision=chosen,
                    reason=reason or "Existing coverage rule",
                    evidence=row["evidence"],
                    trial_id=row["trial_id"],
                    alignment_sha256=row["candidate_alignment_sha256"]
                    if chosen == "alternative"
                    else row["baseline_alignment_sha256"]
                    if chosen == "baseline"
                    else "",
                )
            )
    if expected:
        raise TwigError(f"{path}: missing issued exception {next(iter(expected))}")
    return families, copies


def _run_exceptions(args):
    """Publish a worksheet or route its explicit decisions through the ordinary exporter."""
    if not args.align:
        raise TwigError("Exception tables require --align")
    if args.exceptions and (
        args.retained_copy_review
        or args.candidates
        or args.flag_family
        or args.copy_evidence
    ):
        raise TwigError(
            "Use review worksheet to issue new exceptions, or review apply --reviews for direct copy assessments"
        )
    out, align = args.output.resolve(), args.align.resolve()
    if out.exists():
        raise TwigError(f"Choose a new output directory: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as temp:
        tmp = Path(temp)
        result = tmp / "result"
        if args.write_exceptions:
            result.mkdir()
            _issue(args, align, result)
        else:
            path = args.exceptions.resolve()
            # Work from snapshots, including the receipt, to preserve exactly what was applied.
            edited, receipt = tmp / "exceptions.tsv", tmp / "issued.json"
            shutil.copyfile(path, edited)
            shutil.copyfile(path.with_name("issued.json"), receipt)
            families, copies = _decode(edited, align)
            reviews, evidence = tmp / "reviews.tsv", tmp / "copy-evidence.tsv"
            _write_table(reviews, families, _FAMILY)
            _write_table(evidence, copies, _COPY)
            _export_review(
                Namespace(
                    output=result, align=align, reviews=reviews, copy_evidence=evidence
                )
            )
            provenance = json.loads((result / "review.json").read_text())
            for normalized in (reviews, evidence):
                provenance[str(out / normalized.name)] = provenance.pop(str(normalized))
            for snapshot in (edited, receipt):
                shutil.copyfile(snapshot, result / snapshot.name)
                provenance[str(out / snapshot.name)] = digest_file(snapshot)
            (result / "review.json").write_text(json.dumps(provenance, indent=2) + "\n")
        result.rename(out)
    return out
