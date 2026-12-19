"""A live review consumes finished family receipts independently of run completion."""

import csv
import json
from argparse import Namespace
from pathlib import Path

import pytest
from twig.cli.subcommands import get_parser_tree_infer
from twig.review.live import _LiveReview
from twig.review.session import _history, _save
from twig.treelab.tree_infer import _plan, run_tree_infer
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file

G1, G2 = "OG0016322", "OG0000016"


def _args(tmp):
    root, out = tmp / "align", tmp / "session"
    root.mkdir()
    out.mkdir()
    _atomic_json(
        root / "run.json",
        {"signature": {"coverage": {"min_samples": 4}, "groups": [G1, G2]}},
    )
    return Namespace(
        align=[root], session=out, groups=None, trees=[], genetic_code=None
    )


def _completed(root, group, n=5):
    work = root / "twig-post" / group
    work.mkdir(parents=True, exist_ok=True)
    path = work / "filtered.nt.fa"
    ids = [f"{chr(65+i)}__copy" for i in range(n)]
    path.write_text("".join(">" + pid + " original header\nGCTAGG\n" for pid in ids))
    sha = digest_file(path)
    rel = str(path.relative_to(root))
    doc = dict(
        inputs={},
        family=[
            group,
            "completed",
            "eligible" if n >= 4 else "below_min_samples",
            n,
            n,
            rel if n >= 4 else "",
            sha if n >= 4 else "",
        ],
        files={rel: sha},
        copies=[[group, p, p[0], "retained", "retained"] for p in ids],
    )
    _atomic_json(work / "family.json", doc)
    return path


def _decide(
    live, group, scope="inference", key="family", value="hold", reason="inspect"
):
    history = _history(live.db)
    _, evidence, _ = live._context(group, history)
    return live._decide(
        group,
        dict(
            revision=len(history),
            evidence=evidence,
            decision=dict(
                family=group, scope=scope, target=key, value=value, reason=reason
            ),
        ),
        "researcher",
        history,
    )


def _publish(live):
    history = _history(live.db)
    return live._publish(live._queue(history), history, "researcher")


def test_open_before_align_finishes_publish_and_attach_incrementally(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    live = _LiveReview(args)
    assert {r["decision"] for r in live._queue([])["groups"]} == {"waiting"}
    source = _completed(root, G1)
    q = live._queue([])
    assert [r["id"] for r in q["groups"] if r["decision"] == "baseline"] == [G1]
    batch = Path(live._publish(q, [], "test")["path"])
    fam, copies, _ = _plan(batch)
    assert list(fam) == [G1] and len(copies[G1]) == 5
    assert (batch / fam[G1]["selected_alignment"]).read_bytes() == source.read_bytes()
    _completed(root, G2)
    next_batch = Path(_publish(live)["path"])
    assert _plan(next_batch)[0].keys() == {G1, G2} and next_batch != batch
    assert list(_plan(batch)[0]) == [G1]
    trees = batch.parent / "trees"
    (trees / "families" / G1).mkdir(parents=True)
    tree = trees / "families" / G1 / "gene-tree.nwk"
    tree.write_text("(A__copy,B__copy,(C__copy,(D__copy,E__copy)95/97)80/88);")
    row = dict(
        orthogroup=G1,
        status="completed",
        alignment_sha256=digest_file(source),
        tree=str(tree.relative_to(trees)),
        tree_sha256=digest_file(tree),
    )
    receipt = tree.with_name("inference.json")
    _atomic_json(receipt, row)
    assert {r["id"] for r in live._queue([])["groups"] if r["tree"] == "available"} == {
        G1
    }
    family = live._context(G1, [])[0]["families"][G1]
    assert family["tree"]["newick"] == tree.read_text()
    # A matching fit arriving must not force a second identical tree-input export.
    assert _publish(live)["path"] == str(next_batch)
    _atomic_json(receipt, {**row, "alignment_sha256": "wrong"})
    assert (
        "another alignment"
        in next(r for r in live._queue([])["groups"] if r["id"] == G1)["tree_status"]
    )
    assert live._context(G1, [])[0]["families"][G1]["tree"] is None


def test_holds_stale_changes_and_reconnection(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    p = _completed(root, G1)
    _completed(root, G2)
    live = _LiveReview(args)
    original = live._queue([])
    with pytest.raises(TwigError, match="reason"):
        _decide(live, G1, reason="")
    assert _history(live.db) == []
    assert _decide(live, G1) == 1
    with pytest.raises(TwigError, match="changed"):
        live._publish(original, _history(live.db), "test")
    first = Path(_publish(live)["path"])
    fam = _plan(first)[0]
    assert fam[G1]["decision"] == "hold" and fam[G2]["decision"] == "baseline"
    assert (
        first / "gene-trees/alignments" / f"{G1}.nt.fa"
    ).read_bytes() == p.read_bytes()
    args.align = None
    resumed = _LiveReview(args)
    q = resumed._queue(_history(live.db))
    assert next(r for r in q["groups"] if r["id"] == G1)["reason"] == "inspect"
    assert _decide(resumed, G1, value="baseline") == 2
    assert _decide(resumed, G1, "full", "A__copy", "exclude") == 3
    released = Path(_publish(resumed)["path"])
    fam, copies, _ = _plan(released)
    assert (
        fam[G1]["decision"] == "baseline"
        and copies[G1]["A__copy"]["tree_included"] == "False"
    )
    assert _decide(resumed, G1, "full", "B__copy", "exclude") == 4
    assert _plan(Path(_publish(resumed)["path"]))[0][G1]["decision"] == "hold"
    _completed(root, G1, 6)
    row = next(
        r for r in resumed._queue(_history(resumed.db))["groups"] if r["id"] == G1
    )
    assert row["status"] == "error" and "receipt changed" in row["reason"]


def test_verify_source_on_export_and_display_below_coverage(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    source = _completed(root, G1)
    _completed(root, G2, 3)
    live = _LiveReview(args)
    q = live._queue([])
    held = next(r for r in q["groups"] if r["id"] == G2)
    assert held["decision"] == "hold" and held["copies"] == 3 and held["samples"] == 3
    source.write_text(source.read_text().replace("GCT", "AGT"))
    with pytest.raises(TwigError, match="Stale"):
        live._publish(q, [], "researcher")
    assert not list(args.session.glob("published/*/publication.json"))


def test_live_browser_api_while_receipts_arrive(tmp_path):
    import json
    from http.server import ThreadingHTTPServer
    from threading import Thread
    from urllib.request import Request, urlopen

    from twig.review.review import _handler

    args = _args(tmp_path)
    args.reviewer = "Pilot"
    live = _LiveReview(args)
    handler = _handler(args, dict(families={}, pins={}), None, "test", live)
    with ThreadingHTTPServer(("127.0.0.1", 0), handler) as server:
        thread = Thread(target=server.serve_forever, daemon=True)
        thread.start()

        def request(path, body=None):
            url = f"http://127.0.0.1:{server.server_port}/api/{path}"
            req = Request(
                url,
                data=json.dumps(body).encode() if body is not None else None,
                headers={
                    "Authorization": "Bearer test",
                    "Content-Type": "application/json",
                },
            )
            with urlopen(req, timeout=4) as r:
                return json.load(r)

        try:
            assert all(r["decision"] == "waiting" for r in request("queue")["groups"])
            _completed(args.align[0], G1)
            queue = request("queue")
            assert sum(r["decision"] == "baseline" for r in queue["groups"]) == 1
            f = request("family/" + G1)
            request(
                "decision",
                dict(
                    revision=f["revision"],
                    evidence=f["evidence"],
                    decision=dict(
                        family=G1,
                        scope="inference",
                        target="family",
                        value="hold",
                        reason="pilot inspection",
                    ),
                ),
            )
            _completed(args.align[0], G2)
            queue = request("queue")
            batch = request(
                "publish", dict(revision=queue["revision"], evidence=queue["evidence"])
            )
            families = _plan(Path(batch["path"]))[0]
            assert (
                families[G1]["decision"] == "hold"
                and families[G2]["decision"] == "baseline"
            )
            tree_folder = tmp_path / "prior-trees"
            tree_folder.mkdir()
            _atomic_json(tree_folder / "run.json", {"iqtree": "iqtree2"})
            path = tree_folder / "gene-tree.nwk"
            path.write_text("(A__copy,B__copy,(C__copy,(D__copy,E__copy)96/99)90/95);")
            (tree_folder / "trees.tsv").write_text(
                "orthogroup\tstatus\talignment_sha256\ttree\ttree_sha256\n"
                + f"{G2}\tcompleted\t{families[G2]['sha256']}\tgene-tree.nwk\t{digest_file(path)}\n"
            )
            request("trees", {"path": str(tree_folder)})
            assert any(r["tree"] == "available" for r in request("queue")["groups"])
            assert request("family/" + G2)["tree"]["newick"] == path.read_text()
            assert request("family/" + G1)["history"][0]["reason"] == "pilot inspection"
        finally:
            server.shutdown()
            thread.join()


def test_worker_activity_matches_family_and_alignment_and_recovers_after_exit(
    tmp_path, monkeypatch
):
    from twig.utils.activity import _working

    args = _args(tmp_path)
    root = args.align[0]
    out = tmp_path / "trees"
    out.mkdir()
    args.trees = [out]
    legacy_log = root / "attempts" / "retry" / "twig-post" / G2 / "execution.log"
    monkeypatch.setattr("twig.review.live._legacy_worker_logs", lambda: [legacy_log])
    live = _LiveReview(args)

    def row(group):
        return next(
            r for r in live._queue(_history(live.db))["groups"] if r["id"] == group
        )

    assert row(G1)["aligned"] == "awaiting"
    assert row(G2)["aligned"] == "running"
    with _working(root, G1):
        assert row(G1)["aligned"] == "running"
        assert row(G2)["aligned"] == "awaiting"
    # A marker left on disk without a live writer cannot keep a job running.
    (root / ".running" / G1).touch()
    assert row(G1)["aligned"] == "awaiting"

    path = _completed(root, G1)
    sha = digest_file(path)
    assert row(G1)["aligned"] == "completed"
    with _working(out, G1, sha):
        assert row(G1)["tree_progress"] == "running"
    with _working(out, G1, "different"):
        assert row(G1)["tree_progress"] == "awaiting"
    assert row(G1)["tree_progress"] == "awaiting"

    live.summaries[G1]["overview"] = {
        "flagged_ids": ["A__copy", "excluded-id", "A__copy"]
    }
    r = row(G1)
    assert (r["copies"], r["flagged_sequences"], r["unflagged_sequences"]) == (5, 1, 4)
    _decide(live, G1)
    assert row(G1)["aligned"] == "completed" and row(G1)["decision"] == "hold"


def test_terminal_warning_surfaces_before_open_and_preserves_tree_gate(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    original = _completed(root, G1)
    digest = digest_file(original)
    base = root / "twig-post" / G1
    from twig.review.evidence import _json

    def register(file, value):
        _atomic_json(file, value)
        doc["files"][str(file.relative_to(root))] = digest_file(file)

    doc = _json(base / "family.json")
    seq = tmp_path / "source.fa"
    seq.write_text(">A__copy\nATGAAATAACCC\n")
    doc["inputs"] = {"cds_sha256": digest_file(seq)}
    register(base / "inputs.json", {"cds": str(seq)})
    sha = "b" * 64
    register(
        base / "pre.nt.fa.homolog-blocks.json",
        {
            "coordinates": "zero-based, half-open input CDS",
            "external_reference": {"assembly": "Ref"},
            "sample_references": {"A": {"genome": {"sha256": sha}}},
            "sequences": {
                "A__copy": {
                    "terminal_review_intervals": [[6, 12]],
                    "reference": [[3, 9]],
                    "flags": [],
                    "masked": [],
                    "supported_nt": 6,
                    "reference_nt": 6,
                    "fragment_review": [
                        {
                            "kind": "right",
                            "interval": [6, 12],
                            "reason": "conflicting_reference_placement_or_isoform",
                            "own_genome": {
                                "status": "verified_genomic_sequence",
                                "model": "a",
                                "contig": "c",
                                "strand": "-",
                                "segments": [[1, 7]],
                                "terminal_intron": [10, 20],
                            },
                        }
                    ],
                }
            },
        },
    )
    _atomic_json(base / "family.json", doc)
    sj = tmp_path / "SJ.out.tab"
    sj.write_text("c\t11\t20\t2\t2\t1\t4\t1\t9\nc\t11\t20\t1\t1\t0\t9\t0\t7\n")
    empty = tmp_path / "empty.tab"
    empty.touch()
    args.splice_junctions = tmp_path / "splice.tsv"
    args.splice_junctions.write_text(
        "assembly\tgenome_sha256\tlibrary\tstar_junctions\n"
        + f"A\t{sha}\tbud\tSJ.out.tab\nA\t{sha}\tleaf\tempty.tab\n"
    )
    live = _LiveReview(args)
    row = next(x for x in live._queue([])["groups"] if x["id"] == G1)
    assert row["flagged"] and row["flagged_ids"] == ["A__copy"]
    assert (
        row["decision"] == "baseline" and "disputed_terminal_interval" in row["issues"]
    )
    family = live._context(G1, [])[0]["families"][G1]
    span = family["terminal_intervals"]["A__copy"][0]
    assert span["coding"]["stops"] == [[6, "TAA"]]
    assert span["reference"]["covered_nt"] == 3
    assert span["splice"]["unique_reads"] == 4
    assert [x["unique_reads"] for x in span["splice"]["libraries"]] == [4, 0]
    assert digest_file(original) == digest
    sj.write_text(sj.read_text().replace("\t4\t", "\t5\t"))
    with pytest.raises(TwigError, match="changed"):
        _LiveReview(args)


def test_terminal_junction_counts_require_matching_assembly_and_strand(tmp_path):
    import gzip
    import sqlite3
    from contextlib import closing

    from twig.review.junctions import _junction_index, _splice_counts

    sha = "a" * 64
    manifest = tmp_path / "libraries.tsv"
    manifest.write_text(
        "assembly\tgenome_sha256\tlibrary\tstar_junctions\n"
        + f"A\t{sha}\tleaf\tj.tab.gz\n"
    )
    with gzip.open(tmp_path / "j.tab.gz", "wt") as out:
        out.write("c\t10\t19\t2\t1\t0\t4\t1\t12\nc\t10\t19\t0\t0\t0\t7\t0\t12\n")
    index = _junction_index(manifest, tmp_path, {})
    mapped = dict(
        status="verified_genomic_sequence",
        contig="c",
        strand="+",
        terminal_intron=[9, 19],
    )
    with closing(sqlite3.connect(index)) as db:
        assert _splice_counts(db, "A", sha, mapped)["unique_reads"] == 0
        assert _splice_counts(db, "B", sha, mapped)["status"] == "unassessed"
        assert _splice_counts(db, "A", "c" * 64, mapped)["status"] == "unassessed"
        assert (
            _splice_counts(db, "A", sha, dict(mapped, strand="-"))["unique_reads"] == 4
        )
        assert (
            _splice_counts(db, "A", sha, dict(mapped, terminal_intron=None))["status"]
            == "unassessed"
        )
    with gzip.open(tmp_path / "j.tab.gz", "at") as out:
        out.write("c\t10\t19\t2\t1\t0\t4\t1\t12\n")
    with pytest.raises(TwigError, match="Repeated stranded intron"):
        _junction_index(manifest, tmp_path, {})


def test_direct_tree_inference_uses_finished_receipts_and_saved_exclusions(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    source = _completed(root, G1)
    live = _LiveReview(args)
    live._queue([])
    _decide(live, G1, "sample", "A", "exclude")
    _decide(live, G1, "codons", "2-2", "exclude")

    binary = tmp_path / "fake-iqtree"
    binary.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys

if "--version" in sys.argv:
    print("fixture IQ-TREE")
else:
    text = Path("input.fa").read_text()
    assert text.count("GCT") == 4 and "AGG" not in text, text
    Path("ml.treefile").write_text("((T000001,T000002),T000003,T000004);")
""")
    binary.chmod(0o755)
    out = tmp_path / "trees"
    infer = get_parser_tree_infer().parse_args(
        ["-i", str(root), "-o", str(out), "--iqtree", str(binary)]
    )
    run_tree_infer(infer)
    assert not (root / "families.tsv").exists()
    assert "AGG" in source.read_text()
    snapshot = out / "families" / G1 / "reviewed.nt.fa"
    assert "A__copy" not in snapshot.read_text() and "AGG" not in snapshot.read_text()
    assert list(json.loads((out / "run.json").read_text())["alignment_receipts"]) == [
        G1
    ]
    exclusions = out / "input-exclusions.tsv"
    assert exclusions.read_bytes() == (root / "exclusions.tsv").read_bytes()

    live.fits.append(str(out))
    live._queue(_history(live.db))
    assert live._context(G1, _history(live.db))[0]["families"][G1]["tree"]
    _decide(live, G1, "codons", "2-2", "include")
    with (root / "exclusions.tsv").open(newline="") as stream:
        assert [row["scope"] for row in csv.DictReader(stream, delimiter="\t")] == [
            "sample"
        ]
    assert "codons" in exclusions.read_text()

    _completed(root, G2)
    live._queue(_history(live.db))
    _decide(live, G1)
    _decide(live, G2, "codons", "1-2", "exclude")
    infer.output = out2 = tmp_path / "trees-later"
    run_tree_infer(infer)
    with (out2 / "trees.tsv").open(newline="") as stream:
        rows = {r["orthogroup"]: r for r in csv.DictReader(stream, delimiter="\t")}
    assert rows[G1]["status"] == rows[G2]["status"] == "held"
    assert rows[G2]["reason"] == "all codons excluded"


def test_direct_tree_inference_combines_disjoint_running_alignments(tmp_path):
    first, second, pending = (
        tmp_path / name for name in ("first", "second", "pending")
    )
    for root, group in zip((first, second, pending), (G1, G2, "OG100"), strict=True):
        root.mkdir()
        _atomic_json(
            root / "run.json",
            {"signature": {"coverage": {"min_samples": 4}, "groups": [group]}},
        )
    first_source = _completed(first, G1, n=4)
    _completed(second, G2, n=5)
    session = tmp_path / "session"
    session.mkdir()
    live = _LiveReview(
        Namespace(
            align=[second], session=session, groups=None, trees=[], genetic_code=None
        )
    )
    live._queue([])
    _decide(live, G2, "sample", "E", "exclude")
    _decide(live, G2, "codons", "2-2", "exclude")

    binary = tmp_path / "fake-iqtree"
    binary.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys
if "--version" in sys.argv:
    print("fixture IQ-TREE")
else:
    Path("ml.treefile").write_text("((T000001,T000002),T000003,T000004);")
""")
    binary.chmod(0o755)
    out = tmp_path / "combined-trees"
    parser = get_parser_tree_infer()
    args = parser.parse_args(
        [
            "-i",
            str(first),
            str(second / "twig-post"),
            "-i",
            str(pending),
            "-o",
            str(out),
            "--iqtree",
            str(binary),
        ]
    )
    run_tree_infer(args)
    assert (
        out / "families" / G1 / "reviewed.nt.fa"
    ).read_bytes() == first_source.read_bytes()
    edited = (out / "families" / G2 / "reviewed.nt.fa").read_text()
    assert "E__copy" not in edited and "AGG" not in edited and edited.count("GCT") == 4
    assert not (out / "families" / "OG100").exists()
    provenance = json.loads((out / "run.json").read_text())["alignment_inputs"]
    assert [entry["path"] for entry in provenance] == [
        str(first),
        str(second),
        str(pending),
    ]
    assert [list(entry["alignment_receipts"]) for entry in provenance] == [
        [G1],
        [G2],
        [],
    ]
    assert (out / provenance[1]["exclusions_snapshot"]).read_bytes() == (
        second / "exclusions.tsv"
    ).read_bytes()

    # Overlap is checked across planned IDs, including a shard with no receipts.
    _atomic_json(
        pending / "run.json",
        {"signature": {"coverage": {"min_samples": 4}, "groups": [G1]}},
    )
    args.output = tmp_path / "overlapping"
    with pytest.raises(TwigError, match=f"{G1}: overlapping alignment inputs"):
        run_tree_infer(args)
    assert not args.output.exists()


def test_resume_migrates_old_live_exclusions_and_other_sessions_see_them(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    _completed(root, G1)
    live = _LiveReview(args)
    live._queue([])
    data, evidence, _ = live._context(G1, [])
    _save(
        live.db,
        data,
        evidence,
        "first reviewer",
        0,
        evidence,
        [
            {
                "family": G1,
                "scope": "inference",
                "target": "family",
                "value": "hold",
                "reason": "inspect",
            }
        ],
        binding=(G1, live.summaries[G1]["receipt"]),
    )
    assert not (root / "exclusions.tsv").exists()
    _LiveReview(args)
    args.session = tmp_path / "other-session"
    args.session.mkdir()
    other = _LiveReview(args)
    groups = {row["id"]: row for row in other._queue([])["groups"]}
    assert groups[G1]["reason"] == "inspect"
    _decide(other, G1, value="baseline")
    groups = {row["id"]: row for row in live._queue(_history(live.db))["groups"]}
    assert groups[G1]["decision"] == "baseline"


def test_attach_reference_placements_once_and_preserve_decisions(tmp_path):
    args = _args(tmp_path)
    _completed(args.align[0], G1)
    live = _LiveReview(args)
    live._queue([])
    baseline = live._context(G1, [])[1]
    _decide(live, G1)
    path = tmp_path / "placements.tsv"
    path.write_text("family\tpid\tassembly\n" + G1 + "\tA__copy\tA\n")
    args.placements = path
    revised = _LiveReview(args)
    history = _history(revised.db)
    revised._queue(history)
    assert len(history) == 1 and revised._context(G1, history)[1] != baseline
    assert revised.placed[G1]["A__copy"]["assembly"] == "A"
    path.write_text(path.read_text() + G1 + "\tB__copy\tB\n")
    with pytest.raises(TwigError, match="evidence changed"):
        _LiveReview(args)


def test_scoped_placements_stay_bound_to_completed_family(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    source = _completed(root, G1)
    family = source.with_name("family.json")
    report = tmp_path / "reference"
    report.mkdir()
    table = report / "placements.tsv"
    table.write_text("family\tpid\tassembly\n" + G1 + "\tA__copy\tA\n")
    args.placements = report
    rec = dict(
        baseline=str(root),
        baseline_sha256="older run status",
        family_receipts={G1: digest_file(family)},
        status="completed",
        files={"placements.tsv": digest_file(table)},
    )
    _atomic_json(report / "review.json", rec)
    live = _LiveReview(args)
    live._queue([])
    assert (
        live._context(G1, [])[0]["families"][G1]["placements"]["A__copy"]["assembly"]
        == "A"
    )
    family.write_text(family.read_text() + "\n")
    live._queue([])
    with pytest.raises(TwigError, match="receipt"):
        live._context(G1, [])


def test_native_fusion_evidence_visible_without_changing_gate(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    nt = _completed(root, G1)
    # A reviewer can attach the completed rescue to an existing baseline session.
    _LiveReview(args)
    args.rescue = tmp_path / "rescue"
    args.rescue.mkdir()
    path = args.rescue / "chains.json"
    check = dict(
        status="possible_fusion",
        reason="two_or_more_native_loci",
        min_unique_bp=90,
        loci=[
            dict(gene=g, unique_bp=120, transcripts=[g + ".1"]) for g in ("g1", "g2")
        ],
    )
    _atomic_json(
        path,
        [
            dict(
                contig="chr",
                strand="-",
                exons=[[240, 360], [0, 120]],
                native_fusion=check,
            )
        ],
    )
    entry = dict(
        family=G1,
        assembly="Target",
        path=path.name,
        sha256=digest_file(path),
        family_sha256=digest_file(nt.parent / "family.json"),
    )
    _atomic_json(
        args.rescue / "rescue.json",
        dict(
            status="completed",
            baseline_sha256=digest_file(root / "run.json"),
            max_genomic_candidates=2,
            chain_reports=[entry],
        ),
    )
    live = _LiveReview(args)
    live._refresh()
    data, version, _ = live._context(G1, [])
    item = data["families"][G1]
    assert item["family"]["decision"] == "baseline"
    assert len(item["seqs"]) == 5
    assert item["rescue_projections"] == [
        dict(
            assembly="Target",
            rank=1,
            selected=True,
            contig="chr",
            strand="-",
            exons=[[240, 360], [0, 120]],
            **check,
        )
    ]
    args.rescue = None
    resumed = _LiveReview(args)
    resumed._refresh()
    assert resumed._context(G1, [])[1] == version
    _atomic_json(path, [])
    with pytest.raises(TwigError, match="Stale evidence"):
        _LiveReview(args)

    from twig.review.live import _rescue_checks

    chains = [
        dict(
            contig="chr",
            strand="-",
            exons=[[0, 120]],
            native_fusion=check,
            selected=value,
        )
        for value in (True, False, True)
    ]
    _atomic_json(path, chains)
    report_path = path.parent / "rescue.json"
    report = json.loads(report_path.read_text())
    report["chain_reports"][0]["sha256"] = digest_file(path)
    _atomic_json(report_path, report)
    visible = _rescue_checks(path.parent, {G1: root}, {})[G1]["rows"]
    assert [(row["rank"], row["selected"]) for row in visible] == [
        (1, True),
        (2, False),
        (3, True),
    ]


@pytest.mark.parametrize(
    "mode", ["changed", "unchanged", "different_tips", "review_edited"]
)
def test_advisory_tree_preview_keeps_primary(tmp_path, mode):
    args = _args(tmp_path)
    root = args.align[0]
    config = json.loads((root / "run.json").read_text())
    config["signature"]["review_alignment_blocks"] = True
    _atomic_json(root / "run.json", config)
    primary = _completed(root, G1, n=5)
    work = primary.parent
    alt = work / "filtered.candidates/local/filtered.nt.fa"
    alt.parent.mkdir(parents=True)
    alt.write_text(
        "".join(
            f">{n}__copy\nGCT\n"
            for n in ("ABCD" if mode == "different_tips" else "ABCDE")
        )
    )
    report = work / "filtered.adaptive.json"
    _atomic_json(
        report,
        dict(
            selected="configured",
            candidates={
                "configured": {"nt_sha256": digest_file(primary)},
                "local": dict(
                    status="completed", coverage="eligible", nt_sha256=digest_file(alt)
                ),
            },
            local_homology=dict(
                advisory=True,
                preview="local",
                initial="configured",
                scope="combined",
                masks={"A__copy": dict(intervals=[[1, 1]])},
                blocks=[dict(start=2, end=2, status="weak")],
            ),
        ),
    )
    receipt = work / "family.json"
    doc = json.loads(receipt.read_text())
    for f in [alt, report]:
        doc["files"][str(f.relative_to(root))] = digest_file(f)
    _atomic_json(receipt, doc)
    live = _LiveReview(args)
    queue = live._queue([])
    item = next(a for a in queue["groups"] if a["id"] == G1)
    assert item["decision"] == "baseline" and item["block_count"] == 1
    if mode == "review_edited":
        _decide(live, G1, "sample", "E", "exclude")
    exe = tmp_path / "test-iqtree"
    exe.write_text(
        """#!/usr/bin/env python3
from pathlib import Path
import sys
if "--version" in sys.argv:
    print('v3')
else:
    tips=[s[1:] for s in Path("input.fa").read_text().splitlines() if s.startswith(">")]
    if "sensitivity" in Path.cwd().parts and CHANGE:
        tips[0],tips[2]=tips[2],tips[0]
    Path("ml.treefile").write_text("((%s:1,%s:1):1,%s);"%(tips[0],tips[1],",".join(t+":1" for t in tips[2:])))
""".replace("CHANGE", str(mode == "changed"))
    )
    exe.chmod(0o755)
    out = tmp_path / "fit"
    opts = get_parser_tree_infer().parse_args(
        [
            "-i",
            str(root),
            "-o",
            str(out),
            "--iqtree",
            str(exe),
            "--bootstrap",
            "0",
            "--block-sensitivity",
        ]
    )
    run_tree_infer(opts)
    with (out / "block-sensitivity.tsv").open() as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert row["status"] == mode
    if mode in {"changed", "unchanged"}:
        assert int(row["rf"]) == (2 if mode == "changed" else 0)
        assert row["primary_sha256"] == digest_file(primary)
        args.trees = [out]
        new = _LiveReview(args)
        new._queue([])
        data, _, _ = new._context(G1, [])
        advisory = data["families"][G1]["block_advisory"]
        assert advisory["comparison"]["status"] == mode
        assert advisory["masks"] == {"A__copy": [[1, 1]]}
        assert advisory["mode"] == "combined"
    alt.write_text("stale")
    opts.output = tmp_path / "retry"
    if mode != "review_edited":
        with pytest.raises(TwigError, match="invalid block preview"):
            run_tree_infer(opts)
