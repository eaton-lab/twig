"""Review atomically published family receipts while alignment and inference continue."""

import csv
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
    _tree_evidence,
)
from twig.review.junctions import _junction_index
from twig.review.overview import _overview
from twig.review.pins import _inside
from twig.review.session import _coverage, _handoff, _save, _state
from twig.review.terminal import _terminal_evidence
from twig.review.trees import _tree, _view
from twig.seqlab.align_cds import _profile_records
from twig.seqlab.orthogroup_cds import GROUP_LABEL
from twig.seqlab.review_exceptions import _flagged_rows, _review_advisories
from twig.utils import TwigError
from twig.utils.activity import _busy, _legacy_worker_logs
from twig.utils.provenance_schema import _atomic_json, digest_file


def _stamp(path):
    try:
        stat = path.stat()
        return stat.st_ino, stat.st_size, stat.st_mtime_ns
    except FileNotFoundError:
        return None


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
    for group, pid, taxon, pre, post in doc["copies"]:
        if group != g or pid in rows or not taxon:
            raise TwigError(f"{g}: inconsistent copy ledger")
        rows[pid] = dict(
            orthogroup=g,
            protein_id=pid,
            taxon=taxon,
            pretrim_status=pre,
            baseline_status=post,
        )
    if len(rows) != count:
        raise TwigError(f"{g}: input count differs from copy ledger")
    seqs, source = {}, ""
    reason = coverage if status == "completed" else status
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
            and _coverage(policy, {rows[p]["taxon"] for p in ids})["failed"]
        ):
            raise TwigError(f"{g}: retained copies contradict the coverage receipt")
        if len(ids) < 4:
            reason = "fewer than four tips"
    core = None
    for relpath, digest in doc["files"].items():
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
    roster = {p: r["taxon"] for p, r in item["copies"].items()}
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
        taxa=len({roster[p] for p in seqs}),
        columns=columns,
        called=called,
        informative=informative,
        exceptions=flags,
        shared_core=item["shared_core"],
        terminal_ids=set(item["terminal_intervals"] or ()),
    )


class _LiveReview:
    """Index completed receipts; read sequence evidence only for the requested operation."""

    def __init__(self, args):
        self.lock = RLock()
        self.directory = args.session.resolve()
        self.db = self.directory / "session.sqlite"
        self.config = self.directory / "live.json"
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
            if self.policy is not None and self.policy != sig["coverage"]:
                raise TwigError("Alignment projects have different coverage rules")
            self.policy = sig["coverage"]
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
        for key in ("species_tree", "placements", "outgroup", "splice_junctions"):
            opt = getattr(args, key, None)
            value = str(opt.resolve()) if isinstance(opt, Path) else opt
            if self.config.exists() and value and value != config.get(key):
                raise TwigError(f"{key} differs from the saved evidence")
            config.setdefault(key, value)
        self.pins = {}
        self.junctions = _junction_index(
            config["splice_junctions"], self.directory, self.pins
        )
        self.outgroup = config["outgroup"]
        self.species = (
            _tree(_pin(config["species_tree"], self.pins))
            if config["species_tree"]
            else None
        )
        if self.species is not None and self.outgroup:
            if self.outgroup not in self.species.get_tip_labels():
                raise TwigError("Outgroup must match a species-tree taxon")
            self.species = self.species.unroot().root(self.outgroup)
        report = Path(config["placements"]) if config["placements"] else None
        align_hashes = {digest_file(Path(n) / "run.json") for n in self.signatures}
        base = None
        if report:
            receipt = (report if report.is_dir() else report.parent) / "review.json"
            if receipt.is_file():
                base = _json(receipt).get("baseline_sha256")
                if base not in align_hashes:
                    raise TwigError(
                        "Reference placements belong to another alignment run"
                    )
        self.placed, self.hits, self.reference = _placements(report, base, self.pins)
        if config.get("evidence_pins", self.pins) != self.pins:
            raise TwigError("Registered review evidence changed")
        config["evidence_pins"] = self.pins
        self.tree_screens = {}
        config["signatures"] = self.signatures
        config["trees"] = list(
            dict.fromkeys(
                config["trees"] + [str(p.resolve()) for p in args.trees or []]
            )
        )
        _atomic_json(self.config, config)
        with closing(sqlite3.connect(self.db)) as conn, conn:
            conn.execute(
                "create table if not exists decisions(revision integer primary key, evidence text, reviewer text, utc text, family text, scope text, target text, value text, reason text)"
            )
            conn.execute(
                "create table if not exists bindings(family text primary key, receipt text not null)"
            )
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

    def _refresh(self):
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
                if monotonic() > deadline:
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
                    for row in csv.DictReader(StringIO(complete), delimiter="\t"):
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

    def _queue(self, history, refresh=True):
        if refresh:
            self._refresh()
        state = _state(history)
        groups = []
        for g in sorted(self.roots):
            s = self.summaries.get(g, {})
            flags = s.get("exceptions", [])
            gate = state.get(g, {}).get("inference", {}).get("family", {})
            copies = state.get(g, {}).get("full", {})
            excluded = {
                p for p, choice in copies.items() if choice["value"] == "exclude"
            }
            sha = self._membership_sha(g, s.get("sha"), excluded)
            _, tree = self._selected_tree(g, sha)
            waiting = not s
            decision = "waiting" if waiting else s.get("decision", "hold")
            reason = s.get("reason", "Awaiting completed alignment")
            if gate.get("value") == "hold":
                decision, reason = "hold", gate["reason"]
            if excluded and s.get("decision") == "baseline":
                item, _ = _family(self.roots[g], g, self.policy)
                members = set(item["seqs"]) - excluded
                if (
                    len(members) < 4
                    or _coverage(
                        self.policy, {item["copies"][p]["taxon"] for p in members}
                    )["failed"]
                ):
                    decision, reason = "hold", "Edited membership fails tree coverage"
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
                    flagged=bool(flagged) or weak_core,
                    shared_core=core,
                    flagged_ids=sorted(flagged),
                    issues=sorted(
                        ({"weak_shared_core"} if weak_core else set())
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
                    reviewed=g in state,
                    decision=decision,
                    reason=reason,
                    copies=s.get("copies", 0),
                    taxa=s.get("taxa", 0),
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
            reference=self.reference.get("taxon"),
            reference_meta=self.reference,
            publications=[self._published(name) for name in self.publications],
        )

    def _membership_sha(self, g, baseline, excluded):
        if not excluded:
            return baseline
        for pub in reversed(self.publications.values()):
            entry = pub["alignments"].get(g)
            if (
                entry
                and entry["baseline"] == baseline
                and set(entry["excluded"]) == excluded
            ):
                return entry["sha256"]
        return None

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
        excluded = {
            p
            for p, c in _state(history).get(g, {}).get("full", {}).items()
            if c["value"] == "exclude"
        }
        expected = self._membership_sha(g, item["family"]["sha256"], excluded)
        folder, row = self._selected_tree(g, expected)
        if detail:
            item["placements"] = self.placed.get(g, {})
            for pid, place in item["placements"].items():
                if (
                    pid not in item["copies"]
                    or place["taxon"] != item["copies"][pid]["taxon"]
                ):
                    raise TwigError(
                        f"{g}: reference placement does not match the copy roster"
                    )
            item["hits"] = {
                p: self.hits[p] for p in item["placements"] if p in self.hits
            }
            pins.update(self.pins)
            item["markers"] = _markers(root, g, self.code, pins)
            if row:
                _inside(folder, row["tree"])
                roster = {
                    p: item["copies"][p]["taxon"]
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
                self.tree_screens[g, row["tree_sha256"]] = item["tree"]["screen"].get(
                    "flags", []
                )
            summary["overview"] = _overview(item, self.species is not None)
            item["overview"] = summary["overview"]
        version_inputs = [summary["receipt"], row and row["tree_sha256"], expected]
        if self.junctions:
            version_inputs.append(self.pins[str(self.junctions)])
        version = _digest(version_inputs)
        return (
            dict(
                families={g: item},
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
        data, version, _ = self._context(g, history)
        return _save(
            self.db,
            data,
            version,
            reviewer,
            body["revision"],
            body["evidence"],
            [body["decision"]],
            binding=(g, self.summaries[g]["receipt"]),
        )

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
            state = _state(history)
            entries = {}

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
                )
                with (handoff / "gene-trees/input-manifest.tsv").open() as stream:
                    for row in csv.DictReader(stream, delimiter="\t"):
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
                    "--reviewed",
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
