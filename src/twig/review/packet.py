"""Portable evidence for live alignment review and read-only proposal previews."""

import csv
import json
import re
from argparse import Namespace
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.review.alignment_advisory import _alignment_advisory
from twig.review.live import _LiveReview
from twig.review.pins import _digest, _json
from twig.review.session import _coverage, _history, _state
from twig.seqlab.protein_identity import _source_id
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_SCHEMA = "twig-review-packet-1"
_COLUMNS = "family decision reason alignment tree sequences samples nt_columns informative_sites flagged_sequences cases issues".split()
_TRINITY = re.compile(r"(?:TRINITY_)?(DN\d+_c\d+_g\d+)_i\d+(?:\.p\d+)?")


@contextmanager
def _output(path):
    """Publish complete bundles together and refuse to overwrite prior evidence."""
    path = path.resolve()
    if path.exists():
        raise TwigError(f"Choose a new output directory: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as tmp:
        staging = Path(tmp) / "bundle"
        staging.mkdir()
        yield staging
        if path.exists():
            raise TwigError(f"Output directory already exists: {path}")
        staging.rename(path)


def _line(stream, record):
    print(json.dumps(record, sort_keys=True, allow_nan=False), file=stream)


def _key(pid, assembly, parent):
    if parent and parent["kind"] == "gff":
        if parent.get("gene") and parent.get("contig"):
            return (assembly, "gff", parent["contig"], parent["gene"])
    else:
        source = _source_id(assembly, pid).removeprefix(assembly + "__")
        if match := _TRINITY.fullmatch(source):
            return (assembly, "trinity", match[1])
    return (assembly, "copy", pid)


def _cases(group, item, state, receipt, version):
    """Expose the live evidence under stable family and sample–gene case IDs."""
    seqs = item["seqs"]
    overview = item["overview"]
    parents = item["source_parents"]
    flags = set(overview["flagged_ids"])
    proposals = item["representatives"]
    flags.update(p for proposal in proposals for p in proposal["members"])
    members = defaultdict(list)
    roster = {}
    for pid, seq in seqs.items():
        assembly = item["copies"][pid]["assembly"]
        roster[pid] = assembly
        members[_key(pid, assembly, parents.get(pid))].append(pid)
    tree = item.get("tree") or {}
    family = item["family"]
    source = family["selected_source"]
    width = len(next(iter(seqs.values()), ""))
    # Coverage by column makes poor shared overlap visible even when the four-tip gate passes.
    occupancy = [
        sum(base in "ACGT" for base in col) for col in zip(*seqs.values(), strict=True)
    ]
    evidence = dict(
        alignment=dict(
            path=source,
            sha256=family["sha256"],
            columns=width,
            columns_with_half_copies_callable=sum(
                2 * n >= len(seqs) for n in occupancy
            ),
            callable_fraction=sum(occupancy) / (width * len(seqs))
            if width and seqs
            else None,
        ),
        alignment_advisory=_alignment_advisory(seqs, item["copies"]),
        gate=dict(value=family["decision"], reason=family["reason"]),
        tree=dict(
            status=overview["tree_status"],
            newick=tree.get("newick"),
            screen=tree.get("screen"),
        ),
        shared_core=item.get("shared_core") or "unassessed",
        block_advisory=item.get("block_advisory") or "unassessed",
        issues=overview["issues"],
        reference_loci=overview["reference_loci"],
        rescue_models=item.get("rescue_models") or "unassessed",
        rescue_projections=item.get("rescue_projections") or "unassessed",
        native_neighborhoods=item.get("native_neighborhoods") or "unassessed",
    )

    def case(key, scope, question, actions, details, **extra):
        return dict(
            id=group + "/" + _digest(key)[:20],
            family=group,
            group_key=key,
            scope=scope,
            question=question,
            actions=[*actions, "unresolved"],
            family_receipt=receipt,
            evidence_version=version,
            evidence=details,
            **extra,
        )

    yield case(
        ["family"],
        "inference",
        "Should this family proceed to tree inference?",
        ["baseline", "hold"],
        evidence,
        roster=roster,
        prior_gate=state.get("inference", {})
        .get("family", {})
        .get("value", "baseline"),
        excluded=sorted(
            p for p, c in state.get("full", {}).items() if c["value"] == "exclude"
        ),
    )
    for key, ids in sorted(members.items()):
        if not flags.intersection(ids):
            continue
        ids = sorted(ids)
        representatives = [p for p in proposals if set(p["members"]) <= set(ids)]
        notes = {}
        for p in ids:
            notes[p] = dict(
                parent=parents.get(p) or "unassessed",
                alignment_callable_nt=sum(c in "ACGT" for c in seqs[p]),
                exceptions=[r for r in item["exceptions"] if r["protein_id"] == p],
                terminal_intervals=item["terminal_intervals"].get(p, [])
                if item["terminal_intervals"]
                else [],
                placement=item["placements"].get(p) or "unassessed",
                locus_evidence=(item.get("locus_evidence") or {})
                .get("records", {})
                .get(p)
                or "unassessed",
                hits=item["hits"].get(p, []),
                markers=item["markers"].get(p) or "unassessed",
                tree_flag=(
                    p in tree["screen"].get("flags", [])
                    if (tree.get("screen") or {}).get("status") == "assessed"
                    else "unassessed"
                ),
                saved_full=state.get("full", {}).get(p),
            )
        yield case(
            list(key),
            "full",
            "Which copies belong in the full-family tree?",
            ["include", "exclude"] + (["representative"] if representatives else []),
            dict(copies=notes, representatives=representatives),
            members=ids,
        )


def _packet(args):
    session = args.session.resolve()
    live = _LiveReview(
        Namespace(
            session=session, align=None, groups=None, genetic_code=None, trees=None
        ),
        read_only=True,
    )
    selected = set(args.groups or live.roots)
    if selected - live.roots.keys():
        raise TwigError(
            "Unknown packet family: " + ", ".join(sorted(selected - live.roots.keys()))
        )
    live.roots = {g: root for g, root in live.roots.items() if g in selected}
    history = _history(live.db)
    state = _state(history)
    live._refresh(bulk=True)
    with _output(args.output) as out:
        with (out / "families.tsv").open("w") as f, (out / "cases.jsonl").open(
            "w"
        ) as c:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(_COLUMNS)
            queue = live._queue(history, refresh=False)
            for row in queue["groups"]:
                g = row["id"]
                n = 0
                issues = row["issues"]
                flagged = row["flagged_sequences"]
                if digest := live.summaries.get(g, {}).get("receipt"):
                    context, version, receipts = live._context(g, history)
                    item = context["families"][g]
                    issues = sorted(set(issues) | set(item["overview"]["issues"]))
                    flagged = len(
                        set(item["overview"]["flagged_ids"]) & item["seqs"].keys()
                    )
                    for case in _cases(g, item, state.get(g, {}), digest, version):
                        if case["scope"] == "inference":
                            case["evidence"]["receipt"] = dict(
                                path=str(receipts[g]), sha256=digest
                            )
                        _line(c, case)
                        n += 1
                writer.writerow(
                    [
                        g,
                        row["decision"],
                        row["reason"],
                        row["aligned"],
                        row["tree_status"],
                        row["copies"],
                        row["samples"],
                        row["columns"],
                        row["informative"],
                        flagged,
                        n,
                        ";".join(issues),
                    ]
                )
        if _history(live.db) != history:
            raise TwigError("Review decisions changed during export. Retry the packet.")
        manifest = dict(
            schema=_SCHEMA,
            revision=len(history),
            coverage=live.policy,
            files={
                name: digest_file(out / name)
                for name in ("families.tsv", "cases.jsonl")
            },
        )
        manifest["packet"] = _digest(manifest)
        (out / "packet.json").write_text(json.dumps(manifest, indent=2) + "\n")
        with (out / "cases.jsonl").open() as cases, (
            out / "proposals.template.jsonl"
        ).open("w") as template:
            for line in cases:
                case = json.loads(line)
                _line(
                    template,
                    dict(
                        packet=manifest["packet"],
                        case=case["id"],
                        action="unresolved",
                        evidence=[],
                        reason="",
                    ),
                )
    return args.output


def _cited(details, ref):
    """Resolve evidence keys or JSON Pointers within this case only."""
    if not isinstance(ref, str) or not ref:
        return False
    if not ref.startswith("/"):
        return ref in details
    value = details
    for key in ref[1:].split("/"):
        key = key.replace("~1", "/").replace("~0", "~")
        if isinstance(value, dict) and key in value:
            value = value[key]
        elif (
            isinstance(value, list)
            and re.fullmatch(r"0|[1-9][0-9]{0,8}", key)
            and int(key) < len(value)
        ):
            value = value[int(key)]
        else:
            return False
    return True


def _proposal(case, row):
    """Translate one cited, scoped proposal into hypothetical full-family changes."""
    action = row.get("action")
    if action not in case["actions"]:
        raise TwigError(f"{case['id']}: unsupported action {action!r}")
    allowed = {"case", "packet", "action", "evidence", "reason"}
    if action in ("include", "exclude", "representative"):
        allowed.add("target")
    if action == "representative":
        allowed.add("proposal")
    if set(row) - allowed:
        raise TwigError(f"{case['id']}: unexpected fields for {action}")
    refs = row.get("evidence", [])
    if not isinstance(refs, list) or any(
        not _cited(case["evidence"], ref) for ref in refs
    ):
        raise TwigError(f"{case['id']}: unknown evidence reference")
    if action == "unresolved":
        return []
    if not isinstance(row.get("reason"), str) or not row["reason"].strip() or not refs:
        raise TwigError(
            f"{case['id']}: supply a reason and evidence keys from this case"
        )
    if case["scope"] == "inference":
        return [("inference", "family", action)]
    target = row.get("target")
    if target not in case["members"]:
        raise TwigError(f"{case['id']}: choose a member of this case")
    if action == "representative":
        from twig.review.representatives import _representative_events

        events = _representative_events(
            case["family"], row, case["evidence"]["representatives"]
        )
        return [(e["scope"], e["target"], e["value"]) for e in events]
    return [("full", target, action)]


def _preview(args):
    root = args.packet
    manifest = _json(root / "packet.json")
    packet = manifest.pop("packet", None)
    if manifest.get("schema") != _SCHEMA or _digest(manifest) != packet:
        raise TwigError("Invalid review packet manifest or digest")
    for name in ("families.tsv", "cases.jsonl"):
        if digest_file(root / name) != manifest["files"].get(name):
            raise TwigError(f"Packet checksum mismatch: {name}")
    requests = defaultdict(list)
    with args.proposals.open() as stream:
        for line_no, line in enumerate(stream, 1):
            try:
                row = json.loads(line)
            except json.JSONDecodeError as exc:
                raise TwigError(
                    f"Invalid proposal JSON on line {line_no}: {exc.msg}"
                ) from exc
            if (
                not isinstance(row, dict)
                or row.get("packet") != packet
                or not isinstance(row.get("case"), str)
            ):
                raise TwigError(
                    "Proposal has a missing or mismatched packet or case ID"
                )
            requests[row["case"]].append(row)
    with _output(args.output) as out, (root / "cases.jsonl").open() as cases, (
        out / "preview.jsonl"
    ).open("w") as result:
        family = None
        proposals = []
        changes = {}
        for line in cases:
            case = json.loads(line)
            if case["scope"] == "inference":
                if proposals:
                    _line(
                        result,
                        _outcome(
                            packet, family, manifest["coverage"], proposals, changes
                        ),
                    )
                family, proposals, changes = case, [], {}
            for row in requests.pop(case["id"], []):
                proposals.append(row)
                for scope, target, value in _proposal(case, row):
                    if (scope, target) in changes:
                        raise TwigError(
                            f"Overlapping proposals for {case['family']} / {target}"
                        )
                    changes[scope, target] = value
        if proposals:
            _line(
                result,
                _outcome(packet, family, manifest["coverage"], proposals, changes),
            )
        if requests:
            raise TwigError("Unknown proposal case ID: " + next(iter(requests)))
    return args.output


def _outcome(packet, family, policy, proposals, changes):
    """Apply the whole batch to a copy of the snapshot's membership before checking coverage."""
    roster = family["roster"]
    excluded = set(family["excluded"])
    gate = family["prior_gate"]

    def impact():
        remaining = roster.keys() - excluded
        coverage = _coverage(policy, {roster[p] for p in remaining})
        ready = (
            gate != "hold"
            and family["evidence"]["gate"]["value"] == "baseline"
            and len(remaining) >= 4
            and not coverage["failed"]
        )
        return dict(tips=len(remaining), coverage=coverage, tree_ready=ready)

    before = impact()
    for (scope, target), value in changes.items():
        if scope == "inference":
            gate = value
        elif value == "exclude":
            excluded.add(target)
        else:
            excluded.discard(target)
    return dict(
        packet=packet,
        family=family["family"],
        before=before,
        after=impact(),
        proposals=proposals,
        changes=[dict(scope=s, target=t, value=v) for (s, t), v in changes.items()],
    )
