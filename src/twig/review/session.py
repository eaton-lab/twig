"""Private, versioned review sessions and independently scoped handoffs."""

import fcntl
import json
import os
import re
import shutil
import sqlite3
import zlib
from contextlib import closing, contextmanager
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.locus.annotation import _unique_fasta
from twig.locus.locus_summary import _write_table
from twig.review.evidence import _build, _check, _digest
from twig.seqlab.alignment_exclusions import (
    _codon_range,
    _coverage,
    _edited_alignment,
    _excluded_copies,
)
from twig.treelab.tree_infer import _plan
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file
from twig.utils.legacy import DictReader

_HISTORY = "revision evidence reviewer utc family scope target value reason".split()


@contextmanager
def _writer(directory):
    directory.mkdir(mode=0o700, parents=True, exist_ok=True)
    with (directory / "writer.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise TwigError(
                "Another reviewer is using this session. Stop that server before handing it off."
            ) from exc
        yield


def _open(args):
    db = args.session / "session.sqlite"
    if db.exists():
        if (
            args.align
            or args.worksheet
            or args.trees
            or getattr(args, "rescue_trees", None)
            or args.roots
            or args.placements
            or args.species_tree
            or args.outgroup
            or args.min_ufboot is not None
            or args.genetic_code is not None
        ):
            raise TwigError(
                "Resume with --session and --reviewer only. Use a new session for changed inputs."
            )
        return _load(db)
    if not args.align or not args.worksheet:
        raise TwigError("A new session requires --align and --worksheet")
    if args.roots and not args.trees:
        raise TwigError("--roots requires --trees")
    args.min_ufboot = 95 if args.min_ufboot is None else args.min_ufboot
    if not 0 <= args.min_ufboot <= 100:
        raise TwigError("Projected support threshold must be between 0 and 100")
    data = _build(args)
    version = _digest(data)
    _check(data["pins"])
    with TemporaryDirectory(dir=args.session) as tmp:
        new = Path(tmp) / db.name
        with closing(sqlite3.connect(new)) as conn, conn:
            conn.execute(
                "create table evidence(version text primary key, snapshot blob not null)"
            )
            conn.execute(
                "create table decisions(revision integer primary key, evidence text, reviewer text, utc text, family text, scope text, target text, value text, reason text)"
            )
            conn.execute(
                "insert into evidence values(?,?)",
                (version, zlib.compress(json.dumps(data).encode())),
            )
        new.chmod(0o600)
        os.link(new, db)
    return data, version


def _load(db):
    if not db.is_file():
        raise TwigError(f"Session does not exist: {db}")
    with closing(sqlite3.connect(db)) as conn:
        version, blob = conn.execute("select version,snapshot from evidence").fetchone()
    data = json.loads(zlib.decompress(blob))
    if _digest(data) != version:
        raise TwigError("Review snapshot checksum mismatch")
    _check(data["pins"])
    return data, version


def _history(db, revision=None):
    with closing(sqlite3.connect(db)) as conn:
        conn.row_factory = sqlite3.Row
        rows = [
            dict(r) for r in conn.execute("select * from decisions order by revision")
        ]
    if revision is not None and not 0 <= revision <= len(rows):
        raise TwigError("Unknown decision revision")
    return rows[:revision]


def _validate(data, event):
    g, scope, key, value = (event[k] for k in ("family", "scope", "target", "value"))
    if not isinstance(event["reason"], str) or not event["reason"].strip():
        raise TwigError("Enter a reason for the decision")
    if g not in data["families"]:
        raise TwigError("Unknown family")
    family = data["families"][g]
    if scope == "inference":
        if key != "family" or value not in ("baseline", "hold"):
            raise TwigError("Choose baseline or hold for the family")
    elif scope == "lineage":
        if not isinstance(key, str) or not re.fullmatch(
            r"[A-Za-z0-9][A-Za-z0-9_.-]{0,79}", key
        ):
            raise TwigError(
                "Give the lineage a name using letters, digits, underscores, dots or hyphens"
            )
        if not isinstance(value, dict) or set(value) != {"members", "root"}:
            raise TwigError("Lineage requires members and a root (or null)")
        members, root = value["members"], value["root"]
        if (
            not isinstance(members, list)
            or not members
            or any(p not in family["seqs"] for p in members)
        ):
            raise TwigError("Select at least one aligned member")
        samples = [family["copies"][p]["assembly"] for p in members]
        if len(samples) != len(set(samples)):
            raise TwigError("Choose at most one representative per assembly")
        if root is not None and (
            root not in members
            or family["copies"][root]["assembly"] != data["outgroup"]
        ):
            raise TwigError("Select an included transcript of the declared outgroup")
    elif scope == "sample":
        if value not in {"exclude", "include"} or key not in {
            family["copies"][pid]["assembly"] for pid in family["seqs"]
        }:
            raise TwigError("Choose an aligned sample and a valid decision")
    elif scope == "codons":
        if not isinstance(key, str) or value not in {"exclude", "include"}:
            raise TwigError("Choose a codon range and a valid decision")
        # An existing range can still be removed if a realignment is shorter.
        if value == "exclude" or key not in data.get("state", {}).get("codons", {}):
            _codon_range(key, len(next(iter(family["seqs"].values()), "")) // 3)
    elif scope in {"full", "selection"}:
        allowed = (
            ("include", "exclude")
            if scope == "full"
            else ("eligible", "ineligible", "unassessed")
        )
        if key not in family["seqs"] or value not in allowed:
            raise TwigError("Choose a reviewed alignment member and a valid decision")
    else:
        raise TwigError("Unknown decision scope")


def _save(
    db, data, version, reviewer, revision, evidence, events, binding=None, publish=None
):
    if evidence != version or not reviewer.strip() or not events:
        raise TwigError("Missing decisions, reviewer, or stale evidence version")
    _check(data["pins"])
    with closing(sqlite3.connect(db)) as conn, conn:
        conn.execute("begin immediate")
        current = conn.execute("select count(*) from decisions").fetchone()[0]
        if current != revision:
            raise TwigError("Stale revision. Reload the session before saving.")
        if binding:
            group, receipt = binding
            conn.execute("insert or ignore into bindings values(?,?)", binding)
            if (
                conn.execute(
                    "select receipt from bindings where family=?", (group,)
                ).fetchone()[0]
                != receipt
            ):
                raise TwigError("The alignment receipt for a saved decision changed")
        for event in events:
            _validate(data, event)
            current += 1
            conn.execute(
                "insert into decisions values(?,?,?,?,?,?,?,?,?)",
                (
                    current,
                    version,
                    reviewer,
                    datetime.now(timezone.utc).isoformat(),
                    event["family"],
                    event["scope"],
                    event["target"],
                    json.dumps(event["value"], sort_keys=True),
                    event["reason"].strip(),
                ),
            )
        if publish is not None:
            publish()
    return current


def _state(history):
    state = {}
    for row in history:
        state.setdefault(row["family"], {}).setdefault(row["scope"], {})[
            row["target"]
        ] = dict(
            value=json.loads(row["value"]),
            reason=row["reason"],
            reviewer=row["reviewer"],
            revision=row["revision"],
        )
    return state


def _handoff(
    out, data, state, scope, lineage=None, *, family_items=None, exclusions=None
):
    out.mkdir(parents=True)
    alignments = out / "gene-trees" / "alignments"
    alignments.mkdir(parents=True)
    families, ledger, manifest, checks = [], [], [], []
    for group, item in (
        data["families"].items() if family_items is None else family_items
    ):
        baseline = item["family"]
        choices = state.get(group, {})
        annotations = choices.get("selection", {})
        entries = (exclusions or {}).get(group, {}) if scope == "full" else {}
        root = None
        if scope == "lineage":
            entry = choices.get("lineage", {}).get(lineage)
            if entry is None:
                continue
            members = set(entry["value"]["members"])
            root = entry["value"]["root"]
        elif scope == "selection":
            members = {
                p
                for p in item["seqs"]
                if annotations.get(p, {}).get("value") == "eligible"
            }
        else:
            members = {
                p
                for p in item["seqs"]
                if choices.get("full", {}).get(p, {}).get("value") != "exclude"
            }
        members -= _excluded_copies(entries, item["copies"])
        samples = {item["copies"][p]["assembly"] for p in members}
        check = _coverage(data["policy"], samples)
        unchanged = scope == "full" and members == item["seqs"].keys()
        # Honor an explicitly approved baseline on an untouched replay. Every new
        # membership must satisfy coverage and IQ-TREE's four-tip requirement.
        reason = baseline["reason"]
        decision = baseline["decision"]
        if not unchanged and (check["failed"] or len(members) < 4):
            decision = "hold"
            reason = (
                "below study coverage" if check["failed"] else "fewer than four tips"
            )
        gate = choices.get("inference", {}).get("family", {})
        if hold := entries.get(("inference", "family")):
            gate = dict(value="hold", reason=hold["reason"])
        if scope == "full" and gate.get("value") == "hold":
            decision, reason = "hold", gate["reason"]
        held = decision == "hold"
        sha, rel = "", ""
        # Keep the membership alignment even when it fails the study coverage rule;
        # only passing families enter the inference manifest.
        if members:
            path = alignments / f"{group}.nt.fa"
            if any(scope == "codons" for scope, _ in entries):
                raw, _ = _edited_alignment(
                    Path(baseline["selected_source"]),
                    baseline["sha256"],
                    members,
                    entries,
                )
                if raw:
                    path.write_bytes(raw)
                else:
                    held, decision, reason = True, "hold", "all codons excluded"
            elif members == item["seqs"].keys():
                shutil.copyfile(baseline["selected_source"], path)
                if digest_file(path) != baseline["sha256"]:
                    raise TwigError(f"{group}: baseline changed during export")
            else:
                # Preserve original header descriptions and letter case as well as columns.
                source = Path(baseline["selected_source"])
                with path.open("x") as stream:
                    for header, seq in _unique_fasta(source):
                        if header.split()[0] in members:
                            stream.write(f">{header}\n{seq}\n")
                if digest_file(source) != baseline["sha256"]:
                    raise TwigError(f"{group}: baseline changed during export")
            if not held:
                sha, rel = digest_file(path), str(path.relative_to(out))
                manifest.append(
                    dict(
                        orthogroup=group,
                        alignment_from_project_root=rel,
                        sha256=sha,
                        decision=decision,
                    )
                )
        checks.append(
            dict(
                orthogroup=group,
                scope=scope,
                lineage=lineage,
                analyst_root=root,
                alignment_members=len(members),
                observed=check["observed"],
                failed=check["failed"],
                tree_handoff=not held,
            )
        )
        families.append(
            dict(
                orthogroup=group,
                decision=decision,
                reason=reason,
                selected_alignment=rel,
                sha256=sha,
            )
        )
        for pid, original in item["copies"].items():
            annotation = annotations.get(pid, {})
            full = choices.get("full", {}).get(pid, {})
            ledger.append(
                dict(
                    **{
                        **original,
                        "decision": decision,
                        "tree_included": pid in members and not held,
                        "alignment_sha256": sha,
                        "selection_eligibility": annotation.get("value", "unassessed"),
                    },
                    membership=pid in members,
                    full_decision=full.get("value", "baseline"),
                    full_reason=full.get("reason", ""),
                    selection_reason=annotation.get("reason", ""),
                    analyst_root=bool(root and root == pid),
                )
            )
    _write_table(
        out / "gene-trees/input-manifest.tsv",
        manifest,
        ["orthogroup", "alignment_from_project_root", "sha256", "decision"],
    )
    _write_table(
        out / "families.tsv",
        families,
        ["orthogroup", "decision", "reason", "selected_alignment", "sha256"],
    )
    _write_table(out / "copies.tsv", ledger, list(ledger[0]))
    _write_table(out / "coverage.tsv", checks, list(checks[0]))
    _plan(out)
    return len(manifest)


def _export(args):
    db = args.session / "session.sqlite"
    data, version = _load(db)
    history = _history(db, args.revision)
    state = _state(history)
    output = args.output.resolve()
    if output.exists():
        raise TwigError(f"Choose a new output directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        out = Path(tmp) / "export"
        out.mkdir()
        counts = {}
        for scope in ("full", "selection"):
            counts[scope] = _handoff(out / scope, data, state, scope)
        for name in sorted(
            {name for f in state.values() for name in f.get("lineage", {})}
        ):
            counts["lineages/" + name] = _handoff(
                out / "lineages" / name, data, state, "lineage", name
            )
        _write_table(out / "decisions.tsv", history, _HISTORY)
        (out / "export.json").write_text(
            json.dumps(
                dict(
                    schema="twig-review-export-1",
                    exporter_sha256=digest_file(Path(__file__)),
                    revision=len(history),
                    evidence=version,
                    coverage=data["policy"],
                    eligible=counts,
                    files={
                        str(p.relative_to(out)): digest_file(p)
                        for p in sorted(out.rglob("*"))
                        if p.is_file()
                    },
                ),
                indent=2,
            )
            + "\n"
        )
        out.rename(output)
    return output


def _import(args):
    db = args.session / "session.sqlite"
    data, version = _load(db)
    with args.input.open(newline="") as stream:
        events = list(DictReader(stream, delimiter="\t"))
    for event in events:
        if event["evidence"] != version:
            raise TwigError("Imported row refers to a different evidence snapshot")
        event["value"] = json.loads(event["value"])
    return _save(db, data, version, args.reviewer, args.revision, version, events)
