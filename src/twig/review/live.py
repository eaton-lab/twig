"""Review atomically published family receipts while alignment and inference continue."""

import shlex
import sqlite3
from argparse import Namespace
from collections import Counter
from contextlib import closing
from datetime import datetime, timezone
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import RLock
from time import monotonic

from twig.review.evidence import (
    _check,
    _digest,
    _json,
    _markers,
    _pin,
    _placements,
    _source_parents,
    _tree_evidence,
)
from twig.review.junctions import _junction_index
from twig.review.native import _bound_neighborhoods, _read_neighborhoods
from twig.review.overview import _overview
from twig.review.pins import _inside
from twig.review.representatives import (
    _representative_events,
    _representatives,
    _transcript_spans,
)
from twig.review.rescue_placement import _ConservedIntervals, _rescue_models
from twig.review.session import _handoff, _history, _save, _state
from twig.review.terminal import _terminal_evidence
from twig.review.trees import _tree, _view
from twig.seqlab.align_cds import _profile_records
from twig.seqlab.alignment_exclusions import (
    SCOPES,
    _coverage,
    _edited_alignment,
    _excluded_copies,
    _exclusion_writer,
    _read_exclusions,
    _write_exclusions,
)
from twig.seqlab.orthogroup_cds import GROUP_LABEL
from twig.seqlab.review_exceptions import _flagged_rows, _review_advisories
from twig.utils import TwigError
from twig.utils.activity import _busy, _legacy_worker_logs
from twig.utils.provenance_schema import _atomic_json, digest_file
from twig.utils.legacy import renamed
from twig.utils.legacy import DictReader


def _stamp(path):
    try:
        stat = path.stat()
        return stat.st_ino, stat.st_size, stat.st_mtime_ns
    except FileNotFoundError:
        return None


def _rescue_checks(path, roots, pins, conserved=None):
    """Bind advisory rescue chains to the original run and family receipts."""
    grouped = {}
    if not path:
        if conserved:
            raise TwigError("--conserved-neighborhoods requires --rescue")
        return grouped
    directory = Path(path)
    report = _json(_pin(directory / "rescue.json", pins))
    if report.get("status") != "completed":
        raise TwigError("Supply a completed targeted locus-revise rescue")
    if report.get("baseline_sha256") not in {
        digest_file(root / "run.json") for root in set(roots.values())
    }:
        raise TwigError("Rescue evidence belongs to a different alignment run")
    for entry in report.get("chain_reports", []):
        family = entry["family"]
        if family not in roots:
            continue
        receipt = entry["family_sha256"]
        _pin(roots[family] / "twig-post" / family / "family.json", pins, receipt)
        chains = _json(_pin(_inside(directory, entry["path"]), pins, entry["sha256"]))
        record = grouped.setdefault(family, dict(receipt=receipt, rows=[]))
        rows = record["rows"]
        for rank, chain in enumerate(chains, 1):
            check = chain["native_fusion"]
            selected = chain.get("selected", rank <= report["max_genomic_candidates"])
            if selected or check["status"] == "possible_fusion":
                rows.append(
                    dict(
                        assembly=entry["assembly"],
                        rank=rank,
                        selected=selected,
                        contig=chain["contig"],
                        strand=chain["strand"],
                        exons=chain["exons"],
                        **check,
                    )
                )
    trace = _ConservedIntervals(conserved, pins) if conserved else None
    _rescue_models(directory, report, roots, grouped, pins, trace)
    return grouped


def _active_core(root, group):
    """Only show pre-alignment evidence committed by a completed pre stage."""
    checkpoint = root / ".align-checkpoints" / (group + ".json")
    if not checkpoint.is_file():
        return None
    pre = _json(checkpoint).get("stages", {}).get("align-pre", {})
    name = "pre.nt.fa.shared-core.json"
    if not (digest := pre.get("files", {}).get(name)):
        return None
    file = _inside(root, Path(pre["folder"]) / name)
    if file.parent.name != group or not file.is_file() or digest_file(file) != digest:
        return None
    return _json(file)


def _family(root, g, policy, *, terminal_detail=False, junctions=None):
    pins = {}
    receipt = _pin(root / "twig-post" / g / "family.json", pins)
    doc = _json(receipt)
    group, status, coverage, count, retained, rel, sha = doc["family"]
    if group != g or (coverage == "eligible") != bool(rel):
        raise TwigError(f"{g}: inconsistent alignment receipt")
    rows = {}
    for group, pid, assembly, pre, post in doc["copies"]:
        if group != g or pid in rows or not assembly:
            raise TwigError(f"{g}: inconsistent copy ledger")
        rows[pid] = dict(
            orthogroup=g,
            protein_id=pid,
            assembly=assembly,
            pretrim_status=pre,
            baseline_status=post,
        )
    if len(rows) != count:
        raise TwigError(f"{g}: input count differs from copy ledger")
    seqs, source = {}, ""
    reason = coverage if status == "completed" else status
    if status == "deferred":
        for name, pin in doc["files"].items():
            if name.endswith("/pre.nt.fa.complexity.json"):
                limits = _json(_pin(_inside(root, name), pins, pin))
                reason = "Deferred before alignment. " + ", ".join(
                    f"{k} {limits[k]} > {limits['limits'][k]}"
                    for k in limits["reasons"]
                )
    if status == "completed" and not rel:
        # A below-coverage family may still have a final, inspectable alignment.
        candidates = [
            n
            for n in doc["files"]
            if Path(n).name == "filtered.nt.fa" and Path(n).parent.name == g
        ]
        if len(candidates) == 1:
            rel = candidates[0]
            sha = doc["files"][rel]
    if rel:
        if status != "completed" or doc["files"].get(rel) != sha:
            raise TwigError(f"{g}: alignment is not bound to a completed receipt")
        source = str(_pin(_inside(root, rel), pins, sha))
        seqs = _profile_records(Path(source), aligned=True)
        ids = {p for p, r in rows.items() if r["baseline_status"] == "retained"}
        if ids != seqs.keys() or len(ids) != retained:
            raise TwigError(f"{g}: alignment and retained copies disagree")
        if coverage == "eligible":
            reason = "default_passed_coverage"
        if (
            coverage == "eligible"
            and _coverage(policy, {rows[p]["assembly"] for p in ids})["failed"]
        ):
            raise TwigError(f"{g}: retained copies contradict the coverage receipt")
        if len(ids) < 4:
            reason = "fewer than four tips"
    core = None
    advisory = None
    locus = None
    for relpath, digest in doc["files"].items():
        if terminal_detail and Path(relpath).name == "locus.json":
            if digest != doc["inputs"].get("locus_sha256"):
                raise TwigError(f"{g}: locus evidence differs from alignment inputs")
            locus = _json(_pin(_inside(root, relpath), pins, digest))
            if locus["records"].keys() != rows.keys() or any(
                r["assembly"] != rows[p]["assembly"]
                for p, r in locus["records"].items()
            ):
                raise TwigError(f"{g}: locus evidence disagrees with the copy roster")
        if source and Path(relpath).name == "filtered.adaptive.json":
            report = _json(_pin(_inside(root, relpath), pins, digest))
            check = report.get("local_homology", {})
            if check.get("advisory"):
                if (
                    check["initial"] != report["selected"]
                    or report["candidates"][report["selected"]]["nt_sha256"] != sha
                ):
                    raise TwigError(f"{g}: advisory refers to another alignment")
                intervals = [
                    b for b in check["blocks"] if b["status"] in {"weak", "unassessed"}
                ]
                if intervals or check.get("preview"):
                    preview = check.get("preview")
                    advisory = dict(
                        blocks=intervals,
                        mode=check.get("scope", "alignment"),
                        insertions=check.get("insertions", []) if preview else [],
                        masks={
                            p: row["intervals"]
                            for p, row in check.get("masks", {}).items()
                        }
                        if preview
                        else {},
                        preview_sha256=report["candidates"][preview]["nt_sha256"]
                        if preview
                        else None,
                    )
        if Path(relpath).name == "pre.nt.fa.shared-core.json":
            core = _json(_pin(_inside(root, relpath), pins, digest))
    family = dict(
        decision="baseline" if coverage == "eligible" and len(seqs) >= 4 else "hold",
        reason=reason,
        selected_source=source,
        sha256=sha,
        status=status,
    )
    return dict(
        family=family,
        copies=rows,
        seqs=seqs,
        shared_core=core,
        block_advisory=advisory,
        locus_evidence=locus,
        locus_flags=doc.get("locus_flags", []),
        terminal_intervals=_terminal_evidence(
            root, doc, rows, pins, detail=terminal_detail, junctions=junctions
        ),
        placements={},
        hits={},
        tree=None,
        exceptions=[],
        markers={},
    ), pins


def _family_summary(root, g, policy):
    item, pins = _family(root, g, policy)
    f, seqs = item["family"], item["seqs"]
    roster = {p: r["assembly"] for p, r in item["copies"].items()}
    flags = _flagged_rows(
        g,
        {},
        {},
        seqs,
        roster,
        f["sha256"],
        None,
        _review_advisories(root, g, seqs, roster, f["selected_source"], {}),
    )
    columns = called = informative = 0
    for col in zip(*seqs.values(), strict=True):
        counts = Counter(b for b in col if b in "ACGT")
        columns += 1
        called += sum(counts.values())
        informative += sum(v >= 2 for v in counts.values()) >= 2
    receipt = root / "twig-post" / g / "family.json"
    return dict(
        id=g,
        receipt=pins[str(receipt.resolve())],
        sha=f["sha256"],
        status=f["status"],
        decision=f["decision"],
        reason=f["reason"],
        copies=len(seqs),
        retained_ids=frozenset(seqs),
        samples=len(
            {policy.get("assembly_map", {}).get(roster[p], roster[p]) for p in seqs}
        ),
        columns=columns,
        called=called,
        informative=informative,
        exceptions=flags,
        shared_core=item["shared_core"],
        block_count=len((item.get("block_advisory") or {}).get("blocks", [])),
        has_preview=bool((item.get("block_advisory") or {}).get("preview_sha256")),
        preview_mode=(item.get("block_advisory") or {}).get("mode"),
        terminal_ids=set(item["terminal_intervals"] or ()),
        locus_flags=set(item["locus_flags"]),
    )


class _LiveReview:
    """Index completed receipts; read sequence evidence only for the requested operation."""

    def __init__(self, args, *, read_only=False):
        self.lock = RLock()
        self.directory = args.session.resolve()
        self.db = self.directory / "session.sqlite"
        self.config = self.directory / "live.json"
        if read_only and not (self.config.is_file() and self.db.is_file()):
            raise TwigError("Packet export requires an existing live review session")
        if self.config.exists():
            config = _json(self.config)
            if args.align and [str(p.resolve()) for p in args.align] != config["align"]:
                raise TwigError("Alignment projects differ from this session")
            if args.groups and sorted(args.groups) != config["groups"]:
                raise TwigError("Family selection differs from this session")
            if args.genetic_code is not None and args.genetic_code != config["code"]:
                raise TwigError("Genetic code differs from this session")
        else:
            if self.db.exists() or not args.align:
                raise TwigError(
                    "A new live session needs --align and a new output directory"
                )
            config = dict(
                align=[str(p.resolve()) for p in args.align],
                groups=sorted(args.groups or []),
                code=args.genetic_code,
                trees=[],
            )
        self.code = config["code"]
        self.roots = {}
        self.signatures = {}
        self.run_stamps = {}
        self.policy = None
        wanted = set(config["groups"])
        for name in config["align"]:
            root = Path(name)
            sig = _json(root / "run.json")["signature"]
            self.run_stamps[name] = _stamp(root / "run.json")
            self.signatures[name] = _digest(sig)
            if self.policy is not None and self.policy != renamed(sig["coverage"]):
                raise TwigError("Alignment projects have different coverage rules")
            self.policy = renamed(sig["coverage"])
            for g in sig["groups"]:
                if wanted and g not in wanted:
                    continue
                if not GROUP_LABEL.fullmatch(g) or g in self.roots:
                    raise TwigError(
                        f"Invalid or overlapping family {g}; use disjoint alignments"
                    )
                self.roots[g] = root
        if not self.roots or wanted - self.roots.keys():
            raise TwigError("Requested families are absent from the alignment plan")
        if config.get("signatures", self.signatures) != self.signatures:
            raise TwigError("The alignment run signature changed")
        # Reference evidence persists with the session and is pinned on first use.
        additions = {
            key
            for key in (
                "placements",
                "native_neighborhoods",
                "rescue",
                "conserved_neighborhoods",
            )
            if getattr(args, key, None) and not config.get(key)
        }
        for key in (
            "species_tree",
            "placements",
            "outgroup",
            "splice_junctions",
            "native_neighborhoods",
            "conserved_neighborhoods",
            "rescue",
        ):
            opt = getattr(args, key, None)
            value = str(opt.resolve()) if isinstance(opt, Path) else opt
            if key in additions:
                config[key] = value
            if self.config.exists() and value and value != config.get(key):
                raise TwigError(f"{key} differs from the saved evidence")
            config.setdefault(key, value)
        self.pins = {}
        self.junctions = _junction_index(
            config["splice_junctions"], self.directory, self.pins, read_only=read_only
        )
        self.outgroup = config["outgroup"]
        self.species = (
            _tree(_pin(config["species_tree"], self.pins))
            if config["species_tree"]
            else None
        )
        if self.species is not None and self.outgroup:
            if self.outgroup not in self.species.get_tip_labels():
                raise TwigError("Outgroup must match a species-tree assembly")
            self.species = self.species.unroot().root(self.outgroup)
        report = Path(config["placements"]) if config["placements"] else None
        base = None
        self.placement_receipts = {}
        if report:
            receipt = (report if report.is_dir() else report.parent) / "review.json"
            if receipt.is_file():
                info = _json(receipt)
                base = info.get("baseline_sha256")
                self.placement_receipts = info.get("family_receipts", {})
                # A live alignment may finish after mapping. Its completed family
                # receipt still binds the exact copies, alignment and parent map.
                if base not in {
                    digest_file(Path(n) / "run.json") for n in self.signatures
                }:
                    if (
                        not self.placement_receipts
                        or info.get("baseline") not in self.signatures
                    ):
                        raise TwigError(
                            "Reference placements belong to another alignment run"
                        )
        self.placed, self.hits, self.reference = _placements(report, base, self.pins)
        self.transcript_spans = _transcript_spans(report)
        self.placement_version = _digest(self.pins) if report else None
        self.neighborhoods = _read_neighborhoods(
            config["native_neighborhoods"], self.pins
        )
        self.rescue = _rescue_checks(
            config["rescue"], self.roots, self.pins, config["conserved_neighborhoods"]
        )
        prior_pins = config.get("evidence_pins", self.pins)
        upgrading_rescue = config["rescue"] and "rescue_model_schema" not in config
        if any(self.pins.get(path) != sha for path, sha in prior_pins.items()) or (
            not additions and not upgrading_rescue and prior_pins != self.pins
        ):
            raise TwigError("Registered review evidence changed")
        config["rescue_model_schema"] = 1
        config["evidence_pins"] = self.pins
        self.tree_screens = {}
        config["signatures"] = self.signatures
        config["trees"] = list(
            dict.fromkeys(
                config["trees"] + [str(p.resolve()) for p in args.trees or []]
            )
        )
        if not read_only:
            _atomic_json(self.config, config)
            with closing(sqlite3.connect(self.db)) as conn, conn:
                conn.execute(
                    "create table if not exists decisions(revision integer primary key, evidence text, reviewer text, utc text, family text, scope text, target text, value text, reason text)"
                )
                conn.execute(
                    "create table if not exists bindings(family text primary key, receipt text not null)"
                )
            self._migrate_exclusions()
        self.exclusions = {}
        self.summaries = {}
        self.indexing = set()
        self.active_align = set()
        self.active_fits = set()
        self.stamps = {}
        self.tree_rows = {}
        self.tree_stamps = {}
        self.fit_stamps = {}
        self.fits = config["trees"]
        self.publications = {}
        for path in sorted(self.directory.glob("published/*/publication.json")):
            self.publications[path.parent.name] = _json(path)

    def _migrate_exclusions(self):
        """Carry forward existing live decisions that still match their receipts."""
        state = _state(_history(self.db))
        if not state:
            return
        with closing(sqlite3.connect(self.db)) as conn:
            bindings = dict(conn.execute("select family,receipt from bindings"))
        pending = {}
        for g, choices in state.items():
            root = self.roots.get(g)
            if root is None or (root / "exclusions.tsv").exists():
                continue
            receipt = root / "twig-post" / g / "family.json"
            if (
                g not in bindings
                or not receipt.is_file()
                or digest_file(receipt) != bindings[g]
            ):
                continue
            for scope in ("inference", "full"):
                for target, choice in choices.get(scope, {}).items():
                    if choice["value"] in {"hold", "exclude"}:
                        pending.setdefault(root, {}).setdefault(g, {})[
                            scope, target
                        ] = {
                            "orthogroup": g,
                            "scope": scope,
                            "target": target,
                            "alignment_sha256": "",
                            "reason": choice["reason"],
                            "reviewer": choice["reviewer"],
                        }
        for root, groups in pending.items():
            with _exclusion_writer(root):
                if not (root / "exclusions.tsv").exists():
                    _write_exclusions(root, groups)

    def _refresh(self, *, bulk=False):
        """Readers see a family only after the writer replaces its final receipt."""
        with closing(sqlite3.connect(self.db)) as conn:
            bound = dict(conn.execute("select family,receipt from bindings"))
        for name, stamp in self.run_stamps.items():
            run = Path(name) / "run.json"
            current = _stamp(run)
            if current != stamp:
                if _digest(_json(run)["signature"]) != self.signatures[name]:
                    raise TwigError(f"Alignment run signature changed: {run}")
                self.run_stamps[name] = current
        # Bound indexing work per refresh so a large completed backlog does not
        # prevent opening the browser or saving a decision on a finished family.
        deadline = monotonic() + 1
        self.indexing.clear()
        for g, root in self.roots.items():
            path = root / "twig-post" / g / "family.json"
            stamp = _stamp(path)
            if g in self.stamps and stamp == self.stamps[g]:
                continue
            if stamp:
                if not bulk and monotonic() > deadline:
                    self.indexing.add(g)
                    self.summaries.pop(g, None)
                    continue
                try:
                    summary = _family_summary(root, g, self.policy)
                    if g in bound and bound[g] != summary["receipt"]:
                        raise TwigError("Family receipt changed after a saved decision")
                    self.summaries[g] = summary
                except (TwigError, OSError, ValueError, KeyError) as exc:
                    self.summaries[g] = dict(id=g, status="error", reason=str(exc))
            else:
                self.summaries.pop(g, None)
            self.stamps[g] = stamp
        directories = [Path(p) for p in self.fits]
        directories.extend(
            self.directory / "published" / n / "trees" for n in self.publications
        )
        for folder in dict.fromkeys(directories):
            table = folder / "trees.tsv"
            stamp = _stamp(table)
            if folder not in self.tree_rows or self.tree_stamps.get(folder) != stamp:
                rows = {}
                if stamp:
                    # Old versions have only a tabular ledger. An interrupted append
                    # must never announce a partially written row as a finished tree.
                    raw = table.read_bytes()
                    complete = raw[: raw.rfind(b"\n") + 1].decode()
                    for row in DictReader(StringIO(complete), delimiter="\t"):
                        if (
                            row.get("status") == "completed"
                            and row.get("orthogroup") in self.roots
                        ):
                            rows[row["orthogroup"]] = row
                self.tree_rows[folder] = rows
                self.tree_stamps[folder] = stamp
            if not folder.is_dir():
                continue
            for g in self.summaries:
                receipt = folder / "families" / g / "inference.json"
                current = _stamp(receipt)
                if current is None:
                    continue
                key = (folder, g)
                if self.fit_stamps.get(key) == current and g in self.tree_rows[folder]:
                    continue
                row = _json(receipt)
                if row.get("orthogroup") != g or row.get("status") != "completed":
                    raise TwigError(f"Invalid completed tree receipt: {receipt}")
                self.tree_rows[folder][g] = row
                self.fit_stamps[key] = current
        self._refresh_activity(directories)

    def _refresh_activity(self, directories):
        """Collect live workers once per refresh; match tree jobs to the reviewed input."""
        roots = {Path(root) for root in self.signatures}
        fits = set(directories)
        self.active_align = {
            g for root in roots for g in _busy(root) if self.roots.get(g) == root
        }
        self.active_fits = {
            (g, sha) for folder in fits for g, sha in _busy(folder).items()
        }
        # Runs begun before worker locks were introduced can still report activity
        # on the worker host. Stale logs alone never count as running.
        legacy_align = {root for root in roots if not (root / ".running").is_dir()}
        legacy_fits = {
            folder
            for folder in fits
            if folder.is_dir() and not (folder / ".running").is_dir()
        }
        if legacy_align or legacy_fits:
            for log in _legacy_worker_logs():
                parent = log.parent
                g = parent.name
                if g not in self.roots:
                    continue
                base = parent.parent.parent
                if log.name == "execution.log" and parent.parent.name == "twig-post":
                    if base.parent.name == "attempts":
                        base = base.parent.parent
                    if base == self.roots[g] and base in legacy_align:
                        self.active_align.add(g)
                elif (
                    log.name == "stdout.log"
                    and parent.parent.name == "families"
                    and base in legacy_fits
                    and (parent / "command.json").is_file()
                ):
                    self.active_fits.add(
                        (g, _json(parent / "command.json")["alignment_sha256"])
                    )

    def _selected_tree(self, g, sha):
        return next(
            (
                (folder, rows[g])
                for folder, rows in reversed(self.tree_rows.items())
                if g in rows and rows[g]["alignment_sha256"] == sha
            ),
            (None, None),
        )

    def _project_exclusions(self, root):
        stamp = _stamp(root / "exclusions.tsv")
        cached = self.exclusions.get(root)
        if cached is None or cached[0] != stamp:
            _, groups = _read_exclusions(root)
            cached = self.exclusions[root] = stamp, groups
        return cached[1]

    def _family_state(self, g, state):
        state = dict(state.get(g, {}))
        root = self.roots[g]
        entries = self._project_exclusions(root).get(g, {})
        # The project manifest is shared by every session. Preserve local lineage
        # and selection decisions, which serve independent downstream analyses.
        if (root / "exclusions.tsv").is_file():
            # The shared file records exclusions only. A receipt-bound positive
            # choice remains evidence of review unless a current exclusion overrides it.
            included = {
                p: row
                for p, row in state.get("full", {}).items()
                if row["value"] == "include"
            }
            for scope in SCOPES:
                state.pop(scope, None)
            if included:
                state["full"] = included
            for (scope, target), row in entries.items():
                state.setdefault(scope, {})[target] = dict(
                    value="hold" if scope == "inference" else "exclude",
                    reason=row["reason"],
                    reviewer=row["reviewer"],
                )
        return state, entries

    def _reviewed_fit(self, g, summary, choices, entries, item=None):
        gate = choices.get("inference", {}).get("family", {})
        decision = summary.get("decision", "hold") if summary else "waiting"
        reason = summary.get("reason", "Awaiting completed alignment")
        if gate.get("value") == "hold":
            return None, set(), "hold", gate["reason"]
        baseline = summary.get("sha")
        if not baseline or decision != "baseline":
            return None, set(), decision, reason
        copy_exclusions = {
            p
            for p, choice in choices.get("full", {}).items()
            if choice["value"] == "exclude"
        }
        if not entries and not copy_exclusions:
            return baseline, set(), decision, reason
        if item is None:
            item, _ = _family(self.roots[g], g, self.policy)
        excluded = _excluded_copies(entries, item["copies"]) | copy_exclusions
        members = set(item["seqs"]) - excluded
        if (
            len(members) < 4
            or _coverage(self.policy, {item["copies"][p]["assembly"] for p in members})[
                "failed"
            ]
        ):
            return None, excluded, "hold", "Edited membership fails tree coverage"
        if members == item["seqs"].keys() and not any(
            scope == "codons" for scope, _ in entries
        ):
            return baseline, excluded, decision, reason
        _, sha = _edited_alignment(
            Path(item["family"]["selected_source"]), baseline, members, entries
        )
        if not sha:
            return None, excluded, "hold", "All codons excluded"
        return sha, excluded, decision, reason

    def _queue(self, history, refresh=True):
        if refresh:
            self._refresh()
        state = _state(history)
        groups = []
        for g in sorted(self.roots):
            s = self.summaries.get(g, {})
            flags = s.get("exceptions", [])
            choices, entries = self._family_state(g, state)
            try:
                sha, _, decision, reason = self._reviewed_fit(g, s, choices, entries)
            except (TwigError, OSError, ValueError) as exc:
                sha, decision, reason = None, "hold", str(exc)
            _, tree = self._selected_tree(g, sha)
            other_tree = any(g in rows for rows in self.tree_rows.values())
            tree_status = (
                "Gene tree available"
                if tree
                else "Tree fits another alignment or membership"
                if other_tree
                else "Awaiting gene tree"
            )
            overview = s.get("overview", {})
            projected_flags = self.tree_screens.get(
                (g, tree and tree["tree_sha256"]), []
            )
            flagged = (
                set(overview.get("flagged_ids", ()))
                | {r["protein_id"] for r in flags}
                | set(projected_flags)
                | s.get("locus_flags", set())
                | s.get("terminal_ids", set())
            )
            core = s.get("shared_core")
            if not s and g in self.active_align:
                core = _active_core(self.roots[g], g)
            weak_core = bool(core and core["status"] == "warning")
            flagged_sequences = len(flagged.intersection(s.get("retained_ids", ())))
            aligned = s.get("status", "awaiting")
            if aligned != "completed" and g in self.active_align:
                aligned = "running"
            elif g in self.indexing or aligned == "rejected":
                aligned = "completed"
            tree_progress = "completed" if tree else "awaiting"
            if not tree and sha and (g, sha) in self.active_fits:
                tree_progress = "running"
                tree_status = "Gene tree inference is running"
            groups.append(
                dict(
                    id=g,
                    flagged=bool(flagged) or weak_core or bool(s.get("block_count")),
                    block_count=s.get("block_count", 0),
                    has_preview=s.get("has_preview", False),
                    preview_mode=s.get("preview_mode"),
                    shared_core=core,
                    flagged_ids=sorted(flagged),
                    issues=sorted(
                        ({"weak_shared_core"} if weak_core else set())
                        | ({"locus_conflict"} if s.get("locus_flags") else set())
                        | ({"divergent_block"} if s.get("block_count") else set())
                        | (
                            {"disputed_terminal_interval"}
                            if s.get("terminal_ids")
                            else set()
                        )
                        | set(overview.get("issues", ()))
                        | {t for r in flags for t in r["trigger"].split(";")}
                    ),
                    flags=projected_flags,
                    aligned=aligned,
                    tree_progress=tree_progress,
                    flagged_sequences=flagged_sequences,
                    unflagged_sequences=s.get("copies", 0) - flagged_sequences,
                    reference_loci=overview.get("reference_loci"),
                    tree_status=tree_status,
                    tree="available" if tree else "unassessed",
                    reviewed=g in state or bool(entries),
                    decision=decision,
                    reason=reason,
                    copies=s.get("copies", 0),
                    samples=s.get("samples", 0),
                    columns=s.get("columns", 0),
                    informative=s.get("informative", 0),
                    called=s.get("called", 0),
                    status=s.get("status", "waiting"),
                    signature=_digest(
                        [s.get("receipt"), tree and tree["tree_sha256"], sha]
                    ),
                )
            )
        return dict(
            live=True,
            groups=groups,
            revision=len(history),
            evidence=_digest(
                [
                    (
                        r["id"],
                        _digest(
                            [
                                self.summaries.get(r["id"], {}).get("receipt"),
                                None,
                                self.summaries.get(r["id"], {}).get("sha"),
                                [
                                    val
                                    for _, val in sorted(
                                        self._project_exclusions(self.roots[r["id"]])
                                        .get(r["id"], {})
                                        .items()
                                    )
                                ],
                            ]
                        ),
                        r["decision"],
                        r["status"],
                    )
                    for r in groups
                ]
            ),
            coverage=self.policy,
            outgroup=self.outgroup,
            species=_view(self.species) if self.species is not None else None,
            reference=self.reference.get("assembly"),
            reference_meta=self.reference,
            publications=[self._published(name) for name in self.publications],
        )

    def _context(self, g, history, detail=True):
        summary = self.summaries.get(g)
        if not summary or "receipt" not in summary:
            raise TwigError("This family does not have a usable alignment receipt yet")
        root = self.roots[g]
        item, pins = _family(
            root, g, self.policy, terminal_detail=detail, junctions=self.junctions
        )
        receipt = root / "twig-post" / g / "family.json"
        if pins[str(receipt.resolve())] != summary["receipt"]:
            raise TwigError("Family receipt changed; refresh before reviewing")
        item["exceptions"] = summary["exceptions"]
        choices, entries = self._family_state(g, _state(history))
        try:
            expected, excluded, _, _ = self._reviewed_fit(
                g, summary, choices, entries, item
            )
        except (TwigError, ValueError):
            # Keep stale column edits visible so the analyst can remove them.
            expected, excluded = None, set()
        folder, row = self._selected_tree(g, expected)
        if detail:
            if g in self.rescue:
                if self.rescue[g]["receipt"] != summary["receipt"]:
                    raise TwigError(
                        "Rescue evidence belongs to a different family receipt"
                    )
                item["rescue_projections"] = self.rescue[g]["rows"]
                item["rescue_models"] = self.rescue[g].get("models", [])
            item["placements"] = self.placed.get(g, {})
            if (
                self.placement_receipts
                and item["placements"]
                and self.placement_receipts.get(g) != summary["receipt"]
            ):
                raise TwigError(
                    f"{g}: reference placements belong to a different family receipt"
                )
            for pid, place in item["placements"].items():
                if (
                    pid not in item["copies"]
                    or place["assembly"] != item["copies"][pid]["assembly"]
                ):
                    raise TwigError(
                        f"{g}: reference placement does not match the copy roster"
                    )
            item["hits"] = {
                p: self.hits[p] for p in item["placements"] if p in self.hits
            }
            pins.update(self.pins)
            item["source_parents"] = _source_parents(root, g, item["copies"], pins)
            if g in self.neighborhoods:
                if self.neighborhoods[g].get("phased"):
                    prepared = (
                        Path(_json(root / "run.json")["signature"]["prepared"])
                        / "prepare.json"
                    )
                    _pin(prepared, pins, self.neighborhoods[g]["prepare_sha256"])
                    item["phased_neighborhoods"] = self.neighborhoods[g]["phased"]
                item["native_neighborhoods"] = _bound_neighborhoods(
                    self.neighborhoods[g], summary["receipt"], item
                )
            item["markers"] = _markers(root, g, self.code, pins)
            if row:
                _inside(folder, row["tree"])
                roster = {
                    p: item["copies"][p]["assembly"]
                    for p in item["seqs"]
                    if p not in excluded
                }
                item["tree"] = _tree_evidence(
                    Namespace(trees=folder, min_ufboot=95),
                    row,
                    roster,
                    expected,
                    pins,
                    self.species,
                    {},
                )
                sensitivity = _inside(
                    folder, Path(row["tree"]).parent / "block-sensitivity.json"
                )
                advisory = item.get("block_advisory")
                if advisory and advisory["preview_sha256"] and sensitivity.is_file():
                    comparison = _json(_pin(sensitivity, pins))
                    if (
                        comparison.get("primary_sha256") == expected
                        and comparison.get("primary_tree_sha256") == row["tree_sha256"]
                        and comparison.get("alternative_sha256")
                        == advisory["preview_sha256"]
                        and comparison.get("status") in {"changed", "unchanged"}
                    ):
                        _pin(
                            _inside(folder, comparison["alternative_tree"]),
                            pins,
                            comparison["alternative_tree_sha256"],
                        )
                        advisory["comparison"] = comparison
                self.tree_screens[g, row["tree_sha256"]] = item["tree"]["screen"].get(
                    "flags", []
                )
            summary["overview"] = _overview(item, self.species is not None)
            item["overview"] = summary["overview"]
            item["representatives"] = _representatives(
                item, choices, self.transcript_spans
            )
        version_inputs = [summary["receipt"], row and row["tree_sha256"], expected]
        if entries:
            version_inputs.append([val for _, val in sorted(entries.items())])
        if self.junctions:
            version_inputs.append(self.pins[str(self.junctions)])
        if g in self.placed:
            version_inputs.append(self.placement_version)
        if g in self.neighborhoods:
            version_inputs.append(_digest(self.neighborhoods[g]))
        if g in self.rescue:
            version_inputs.append(_digest(self.rescue[g]))
        version = _digest(version_inputs)
        return (
            dict(
                families={g: item},
                state=choices,
                policy=self.policy,
                outgroup=self.outgroup,
                species_newick=self.species.write()
                if self.species is not None
                else None,
                pins=pins,
            ),
            version,
            {g: receipt},
        )

    def _decide(self, g, body, reviewer, history):
        root = self.roots[g]
        event = body["decision"]
        scope = event["scope"]

        def save(data, version, events, publish=None):
            return _save(
                self.db,
                data,
                version,
                reviewer,
                body["revision"],
                body["evidence"],
                events,
                binding=(g, self.summaries[g]["receipt"]),
                publish=publish,
            )

        if scope not in SCOPES and scope != "representative":
            data, version, _ = self._context(g, history)
            return save(data, version, [event])
        with _exclusion_writer(root):
            data, version, _ = self._context(g, history)
            events = (
                _representative_events(g, event, data["families"][g]["representatives"])
                if scope == "representative"
                else [event]
            )
            _, groups = _read_exclusions(root)
            entries = groups.setdefault(g, {})

            def publish():
                for change in events:
                    key = (change["scope"], change["target"])
                    if change["value"] in {"exclude", "hold"}:
                        entries[key] = dict(
                            orthogroup=g,
                            scope=key[0],
                            target=key[1],
                            alignment_sha256=self.summaries[g]["sha"]
                            if key[0] == "codons"
                            else "",
                            reason=change["reason"].strip(),
                            reviewer=reviewer,
                        )
                    else:
                        entries.pop(key, None)
                _write_exclusions(root, groups)

            return save(data, version, events, publish)

    def _publish(self, body, history, reviewer):
        # Freeze the set the reviewer saw. New receipts can enter the next release.
        queue = self._queue(history, refresh=False)
        if body.get("evidence") != queue["evidence"] or body.get("revision") != len(
            history
        ):
            raise TwigError("The queue changed; refresh before publishing")
        if not any(r["decision"] == "baseline" for r in queue["groups"]):
            raise TwigError("There are no ready families to publish")
        name = f"r{len(history)}-{queue['evidence'][:12]}"
        target = self.directory / "published" / name
        if name not in self.publications:
            local = _state(history)
            state, exclusions, entries = {}, {}, {}
            for g in self.summaries:
                state[g], exclusions[g] = self._family_state(g, local)

            def family_items():
                for g, summary in sorted(self.summaries.items()):
                    if "receipt" in summary:
                        data, _, _ = self._context(g, history, detail=False)
                        yield g, data["families"][g]

            target.parent.mkdir(exist_ok=True)
            with TemporaryDirectory(dir=target.parent) as tmp:
                temp = Path(tmp) / name
                handoff = temp / "reviewed"
                _handoff(
                    handoff,
                    dict(policy=self.policy),
                    state,
                    "full",
                    family_items=family_items(),
                    exclusions=exclusions,
                )
                with (handoff / "gene-trees/input-manifest.tsv").open() as stream:
                    for row in DictReader(stream, delimiter="\t"):
                        g = row["orthogroup"]
                        entries[g] = dict(
                            sha256=row["sha256"],
                            baseline=self.summaries[g]["sha"],
                            excluded=[
                                p
                                for p, c in state.get(g, {}).get("full", {}).items()
                                if c["value"] == "exclude"
                            ],
                        )
                pub = dict(
                    alignments=entries,
                    created_at=datetime.now(timezone.utc).isoformat(),
                    reviewer=reviewer,
                    revision=len(history),
                    evidence=queue["evidence"],
                    families={
                        r["id"]: dict(
                            status=r["status"],
                            decision=r["decision"],
                            reason=r["reason"],
                            receipt=self.summaries.get(r["id"], {}).get("receipt"),
                        )
                        for r in queue["groups"]
                    },
                    decisions=history,
                )
                pub["files"] = {
                    str(p.relative_to(handoff)): digest_file(p)
                    for p in handoff.rglob("*")
                    if p.is_file()
                }
                _atomic_json(temp / "publication.json", pub)
                temp.rename(target)
            self.publications[name] = pub
        else:
            _check(
                {
                    str(target / "reviewed" / name): sha
                    for name, sha in self.publications[name].get("files", {}).items()
                }
            )
        return self._published(name)

    def _published(self, name):
        target = self.directory / "published" / name
        return dict(
            name=name,
            path=str(target / "reviewed"),
            families=len(self.publications[name]["alignments"]),
            command=shlex.join(
                [
                    "twig",
                    "tree-infer",
                    "-i",
                    str(target / "reviewed"),
                    "-o",
                    str(target / "trees"),
                ]
            ),
        )

    def _register(self, raw):
        if not isinstance(raw, str) or not raw.strip():
            raise TwigError("Enter a tree-infer directory on the server")
        path = Path(raw).expanduser().resolve()
        if not (path / "run.json").is_file() or "iqtree" not in _json(
            path / "run.json"
        ):
            raise TwigError("Choose a tree-infer run directory containing run.json")
        if str(path) not in self.fits:
            cfg = _json(self.config)
            cfg["trees"].append(str(path))
            _atomic_json(self.config, cfg)
            self.fits = cfg["trees"]
        return dict(path=str(path))
