"""Regression tests for DIAMOND output transactions and bounded hit processing."""

import csv
import gzip
import os
import random
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier

import pytest
from twig.cli.subcommands import get_parser_diamond_bl
from twig.seqlab import diamond_bl as bl
from twig.utils.exceptions import TwigError


def _args(query, target, *extra):
    return get_parser_diamond_bl().parse_args(
        ["-q", str(query), "-t", str(target), "--threads", "1", *map(str, extra)]
    )


def test_invalid_requests_do_not_search_or_write(tmp_path, monkeypatch):
    src = tmp_path / "genes.fa"
    src.write_text(">id\nMAA\n")
    alias = tmp_path / "alias"
    os.link(src, alias)
    hits = tmp_path / "hits.tsv"
    hits.write_text("original")
    annotations = tmp_path / "annotation.tsv"
    annotations.write_text("sseqid\tlabel\nid\tname\n")
    monkeypatch.setattr(
        bl, "call_diamond_makedb", lambda *args: pytest.fail("ran makedb")
    )
    for opts, message in [
        (["-o", alias], "Overlapping"),
        (["-o", hits, "--consensus-go-out", hits], "Overlapping"),
        (
            [
                "-o",
                hits,
                "--consensus-go-out",
                tmp_path / "go.tsv",
                "--consensus-go-id",
                "g",
            ],
            "target-annotations",
        ),
        (
            [
                "-o",
                hits,
                "--consensus-go-out",
                tmp_path / "go.tsv",
                "--consensus-go-id",
                "g",
                "--target-annotations",
                annotations,
            ],
            "go_id",
        ),
        (["--compress"], "requires --out"),
        (["--threads", 0], "positive --threads"),
        (["--kwargs-blastp=--out=elsewhere"], "corresponding Twig option"),
    ]:
        with pytest.raises(TwigError, match=message):
            bl.run_diamond_bl(_args(src, src, "--binary", sys.executable, *opts))
    assert hits.read_text() == "original" and not (tmp_path / "go.tsv").exists()
    assert src.read_text() == ">id\nMAA\n"


@pytest.mark.parametrize("empty", [False, True])
def test_ranking_and_go_tables(tmp_path, monkeypatch, empty):
    q = tmp_path / "q.fa"
    db = tmp_path / "db.dmnd"
    q.touch()
    db.touch()
    labels = tmp_path / "labels.tsv"
    labels.write_text("sseqid\tgo_id\nx\tGO:A\nx\tGO:A\nz\tGO:B\n")
    hits = tmp_path / "hits.gz"
    go = tmp_path / "go.gz"

    def search(*args, stdout, tmpdir=None):
        fields = args[8]
        # The same query reappears after q2. Ties follow input order; a
        # high-scoring low-coverage hit must be removed before ranking.
        for qid, sid, score, coverage in (
            []
            if empty
            else [
                ("q1", "z", 80, 90),
                ("q2", "unknown", 99, 90),
                ("q1", "x", 91, 80),
                ("q1", "z", 91, 80),
                ("q1", "z", 99, 25),
            ]
        ):
            row = dict(
                qseqid=qid,
                sseqid=sid,
                bitscore=str(score),
                evalue="1e-10",
                qcovhsp=str(coverage),
            )
            stdout.write("\t".join(row[f] for f in fields) + "\n")

    monkeypatch.setattr(bl, "run_blastp", search)
    bl.run_diamond_bl(
        _args(
            q,
            db,
            "--binary",
            sys.executable,
            "-o",
            hits,
            "--compress",
            "--header",
            "--outfmt",
            "qseqid",
            "sseqid",
            "--best-hit-only",
            "--min-qcov",
            ".5",
            "--target-annotations",
            labels,
            "--consensus-go-out",
            go,
            "--consensus-go-id",
            "family",
        )
    )
    with gzip.open(hits, "rt") as stream:
        assert stream.read().splitlines() == ["qseqid\tsseqid\tgo_id"] + (
            [] if empty else ["q2\tunknown\t", "q1\tx\tGO:A", "q1\tx\tGO:A"]
        )
    with gzip.open(go, "rt") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
        assert [
            (r["go_id"], r["support_n_queries"], r["n_queries_total"]) for r in rows
        ] == ([] if empty else [("GO:A", "1", "2")])


def test_publication_rollback(tmp_path, monkeypatch):
    hits, go = tmp_path / "hits", tmp_path / "go"
    staged = {}
    for dest in (hits, go):
        dest.write_text("original")
        stage = tmp_path / (dest.name + ".new")
        stage.write_text("replacement")
        staged[dest] = stage
    replace = Path.replace

    def fail(path, target):
        if path == staged[go]:
            raise OSError("publication failed")
        return replace(path, target)

    monkeypatch.setattr(Path, "replace", fail)
    with pytest.raises(OSError, match="publication failed"):
        bl._publish(staged, None)
    assert [p.read_text() for p in (hits, go)] == ["original", "original"]


def test_concurrent_same_basename_real_diamond(tmp_path, monkeypatch):
    if not shutil.which("diamond"):
        pytest.skip("requires DIAMOND")
    rng = random.Random(147)
    fastas = []
    for name in ("a", "b"):
        path = tmp_path / name / "proteins.fa"
        path.parent.mkdir()
        path.write_text(
            f">{name}\nM" + "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=128)) + "\n"
        )
        fastas.append(path)
    barrier = Barrier(2)
    makedb = bl.call_diamond_makedb

    def rendezvous(*args):
        path = makedb(*args)
        barrier.wait(timeout=20)
        return path

    monkeypatch.setattr(bl, "call_diamond_makedb", rendezvous)

    def search(query):
        out = query.with_suffix(".tsv")
        bl.run_diamond_bl(
            _args(
                query,
                query,
                "--tmpdir",
                tmp_path / "dbs",
                "-o",
                out,
                "--outfmt",
                "qseqid",
                "sseqid",
            )
        )
        return out.read_text().strip()

    with ThreadPoolExecutor(2) as pool:
        assert list(pool.map(search, fastas)) == ["a\ta", "b\tb"]
    assert not list((tmp_path / "dbs").iterdir())


def test_saved_database_and_prebuilt_target(tmp_path):
    if not shutil.which("diamond"):
        pytest.skip("requires DIAMOND")
    q = tmp_path / "q.fa"
    q.write_text(
        ">gene\nM"
        + "".join(random.Random(3).choices("ACDEFGHIKLMNPQRSTVWY", k=140))
        + "\n"
    )
    out = tmp_path / "hits"
    scratch = tmp_path / "work"
    args = _args(
        q,
        q,
        "--tmpdir",
        scratch,
        "--save-db",
        "-o",
        out,
        "--outfmt",
        "qseqid",
        "sseqid",
    )
    bl.run_diamond_bl(args)
    db = scratch / "q.fa.diamond.dmnd"
    assert db.is_file()
    assert out.read_text() == "gene\tgene\n"
    with pytest.raises(TwigError, match="already exists"):
        bl.run_diamond_bl(args)
    assert out.read_text() == "gene\tgene\n"
    args.force = True
    bl.run_diamond_bl(args)
    bl.run_diamond_bl(
        _args(q, db, "--tmpdir", scratch, "-o", out, "--outfmt", "qseqid", "sseqid")
    )
    assert out.read_text() == "gene\tgene\n"
