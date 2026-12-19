"""Compare real incremental searches against independent clean runs."""

import csv
import gzip
import json
import os
import random
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone

import pytest

from twig.cli.main import main
from twig.seqlab import diamond_pw as pw
from twig.seqlab.orthogroup_cds import _sha256


@pytest.fixture
def panel(tmp_path):
    rng = random.Random(852)
    proteins = [
        "M" + "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=n))
        for n in (84, 103, 132, 173, 211, 89, 145)
    ]
    for assembly, indices in (
        ("A", [0, 1, 2, 3, 4, 5]),
        ("B", [0, 1, 2, 3, 4]),
        ("C", [0, 1, 2, 3, 4, 6]),
    ):
        (tmp_path / f"{assembly}.fa").write_text(
            "".join(f">p{i} {assembly} protein\n{proteins[i]}\n" for i in indices)
        )

    def manifest(order):
        path = tmp_path / f"{order}.tsv"
        path.write_text("assembly\tpep\n" + "".join(f"{t}\t{t}.fa\n" for t in order))
        return path

    return manifest


def _search(manifest, output, extra=""):
    binary = shutil.which("diamond")
    if not binary:
        pytest.skip("requires DIAMOND")
    return main(
        f"search --samples {manifest} -o {output} --jobs 1 --threads 1 --binary {binary} {extra}"
    )


def _hits(root):
    receipt = json.loads((root / "search.json").read_text())
    result = {}
    for hit in receipt["hits"]:
        names = tuple(
            receipt["assemblies"][hit[k]]["assembly"] for k in ("query", "target")
        )
        with gzip.open(root / hit["path"], "rb") as stream:
            result[names] = sorted(stream.read().splitlines())
    return result


def _families(path):
    with (path / "memberships.tsv").open() as stream:
        groups = {}
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["orthogroup"]:
                groups.setdefault(row["orthogroup"], set()).add(row["protein_id"])
    with (path / "unassigned.tsv").open() as stream:
        singles = {r["protein_id"] for r in csv.DictReader(stream, delimiter="\t")}
    return {frozenset(g) for g in groups.values()}, singles


def test_extend_resume_and_compare_both_mcl_modes(panel, tmp_path, monkeypatch, capsys):
    mcl = os.environ.get("TWIG_TEST_MCL") or shutil.which("mcl")
    if not mcl:
        pytest.skip("requires MCL")
    parent = tmp_path / "v1"
    child = tmp_path / "v2"
    fresh = tmp_path / "clean"
    assert _search(panel("AB"), parent) == 0
    # Emulate archived v1 runs which predate the additional per-pair search key.
    for receipt in [parent / "search.json", *parent.glob("pair-*.json")]:
        data = json.loads(receipt.read_text())
        for record in data.get("hits", [data]):
            record.pop("search_key")
        for field in ("command", "started_at", "elapsed_seconds", "attempt_id"):
            data.pop(field, None)
        receipt.write_text(json.dumps(data))
    archived = (parent / "search.json").read_bytes()
    assert _search(panel("AB"), parent) == 0
    assert (parent / "search.json").read_bytes() == archived
    original = {p: _sha256(p) for p in parent.rglob("*") if p.is_file()}
    expanded = panel("BCA")
    extend = f"--extend-from {parent}"
    assert _search(expanded, child, extend + " --plan") == 0
    assert "4 from parent; 5 to search" in capsys.readouterr().out
    assert not child.exists()

    real_blast = pw._blast_pair
    calls = []

    def interrupt(binary, query, db, out, args):
        if calls:
            raise OSError("simulated interruption")
        calls.append(out.name)
        real_blast(binary, query, db, out, args)

    monkeypatch.setattr(pw, "_blast_pair", interrupt)
    assert _search(expanded, child, extend) == 1
    assert not (child / "search.json").exists()
    [failed_record] = (child / "attempts").glob("*.json")
    failed = json.loads(failed_record.read_text())
    assert failed["status"] == "failed" and failed["elapsed_seconds"] >= 0
    assert failed["pairs"]["copied"] == 4 and failed["pairs"]["searched"] == 1
    assert _search(expanded, child, extend + " --plan") == 0
    assert list((child / "attempts").glob("*.json")) == [failed_record]
    assert "5 verified in output; 0 from parent; 4 to search" in capsys.readouterr().out

    def count(binary, query, db, out, args):
        calls.append(out.name)
        real_blast(binary, query, db, out, args)

    monkeypatch.setattr(pw, "_blast_pair", count)
    assert _search(expanded, child, extend) == 0
    assert len(set(calls)) == len(calls) == 5
    assert _search(expanded, child, extend) == 0
    assert len(calls) == 5
    assert original == {p: _sha256(p) for p in parent.rglob("*") if p.is_file()}
    monkeypatch.setattr(pw, "_blast_pair", real_blast)
    assert _search(expanded, fresh) == 0
    assert len(_hits(child)) == 9 and _hits(child) == _hits(fresh)
    assert (
        json.loads((child / "search.json").read_text())["extended_from"]["sha256"]
        == original[parent / "search.json"]
    )
    for mode in ("pair-fit", "geometric-rbh"):
        for source in (child, fresh):
            assert (
                main(
                    f"families -s {source} --scoring {mode} --mcl {mcl} -o {source.parent}/{source.name}-{mode}"
                )
                == 0
            )
        observed = _families(tmp_path / f"v2-{mode}")
        assert observed == _families(tmp_path / f"clean-{mode}")
        assert observed[0] and observed[1] == {"A__p5", "C__p6"}
    assert not (parent / "hits-0-0.tsv.gz").samefile(child / "hits-2-2.tsv.gz")


def test_reject_incompatible_extensions_before_search(panel, tmp_path, monkeypatch):
    parent = tmp_path / "v1"
    child = tmp_path / "v2"
    assert _search(panel("AB"), parent) == 0
    monkeypatch.setattr(
        pw, "_blast_pair", lambda *args: pytest.fail("unexpected BLASTP")
    )
    options = f"--extend-from {parent} --plan"
    assert _search(panel("AC"), child, options) == 1
    assert _search(panel("ABC"), child, options + " --evalue 0.01") == 1
    assert _search(panel("ABC"), parent, options) == 1
    assert _search(panel("ABC"), parent / "child", options) == 1
    protein = tmp_path / "A.fa"
    records = protein.read_text().split(">")[1:]
    for invalid in (
        ">" + ">".join(reversed(records)),
        (">" + ">".join(records)).replace("\nM", "\nW", 1),
    ):
        protein.write_text(invalid)
        assert _search(panel("ABC"), child, options) == 1
    protein.write_text(">" + ">".join(records))
    (parent / "hits-0-1.tsv.gz").write_bytes(b"damaged")
    assert _search(panel("ABC"), child, options) == 1
    assert not child.exists()
    assert _search(panel("ABC"), child, f"--extend-from {parent}") == 1
    assert not (child / "search.json").exists()


def test_manifest_is_required_and_only_input(panel, capsys):
    manifest = panel("AB")
    assert main("diamond-pw --check-only") == 1
    assert "Supply a sample manifest with -i" in capsys.readouterr().err
    for option in ("--input reads.fa", "--print-samples"):
        with pytest.raises(SystemExit) as exc:
            main(f"diamond-pw --samples {manifest} --check-only {option}")
        assert exc.value.code == 2 and option in capsys.readouterr().err
    assert (
        main(
            f"diamond-pw -i {manifest} -o {manifest.parent / 'unused'} "
            "--check-only --binary /unavailable/diamond"
        )
        == 0
    )
    assert not (manifest.parent / "unused").exists()


def test_search_logging_keeps_progress_on_stderr(panel, tmp_path, monkeypatch, capsys):
    manifest = panel("AB")
    output = tmp_path / "search"
    original_inventory = pw._inventory

    def verify_startup(*args, **kwargs):
        captured = capsys.readouterr()
        assert not captured.out
        lines = captured.err.splitlines()
        assert re.fullmatch(
            r"\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} \| INFO \| "
            r"Starting DIAMOND search from .+ in .+",
            lines[0],
        )
        assert "Inventorying protein FASTAs for 2 assemblies" in lines[1]
        return original_inventory(*args, **kwargs)

    with monkeypatch.context() as patch:
        patch.setattr(pw, "_inventory", verify_startup)
        assert _search(manifest, output, "--jobs 2") == 0
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [str(output / "search.json")]
    assert (
        "4 directed pairs: 0 verified in output, 0 from parent, 4 to search"
        in captured.err
    )
    assert "DIAMOND databases ready: 2 built, 0 reused" in captured.err
    assert "DIAMOND pairs completed: 4/4" in captured.err
    assert "Search complete: 4 directed pairs" in captured.err

    assert _search(manifest, output) == 0
    captured = capsys.readouterr()
    assert captured.out.splitlines() == [str(output / "search.json")]
    assert (
        "4 directed pairs: 4 verified in output, 0 from parent, 0 to search"
        in captured.err
    )
    assert "Running " not in captured.err

    assert _search(manifest, output, "--plan") == 0
    captured = capsys.readouterr()
    assert captured.out.startswith("Existing assemblies:")
    assert "Planning DIAMOND search" in captured.err
    assert main(f"diamond-pw --samples {manifest} --check-only") == 0
    captured = capsys.readouterr()
    assert [row.split("\t")[0] for row in captured.out.splitlines()] == ["A", "B"]
    assert "Protein identity check complete: 2 assemblies" in captured.err


@pytest.mark.parametrize("stop_at", ["inventory", "second_pair"])
def test_abrupt_stop_preserves_attempt_and_resumes_only_missing_pairs(
    stop_at, panel, tmp_path, monkeypatch, capsys
):
    diamond = shutil.which("diamond")
    if not diamond:
        pytest.skip("requires DIAMOND")
    manifest = panel("AB")
    output = tmp_path / "search"
    args = [
        "diamond-pw",
        "--samples",
        str(manifest),
        "-o",
        str(output),
        "--jobs",
        "1",
        "--threads",
        "1",
        "--binary",
        diamond,
    ]
    child = """
import os
import sys
from twig.cli.main import main
from twig.seqlab import diamond_pw as pw

stop_at = sys.argv.pop(1)
if stop_at == "inventory":
    pw._inventory = lambda *a, **k: os._exit(137)
else:
    original = pw._blast_pair
    calls = 0

    def stop(*args):
        global calls
        calls += 1
        if calls == 2:
            os._exit(137)
        original(*args)

    pw._blast_pair = stop
raise SystemExit(main())
"""
    process = subprocess.run(
        [sys.executable, "-c", child, stop_at, *args], check=False, capture_output=True
    )
    assert process.returncode == 137, process.stderr.decode()
    receipts = list((output / "attempts").glob("*.json"))
    assert len(receipts) == 1 and not (output / "search.json").exists()
    initial = json.loads(receipts[0].read_text())
    assert initial["status"] == "running" and initial["command"] == ["-c", *args]
    assert initial["finished_at"] is None and initial["elapsed_seconds"] is None
    previous_work = receipts[0].with_suffix(".work")
    assert previous_work.is_dir()

    already_done = {path.name: _sha256(path) for path in output.glob("hits-*.tsv.gz")}
    assert len(already_done) == (1 if stop_at == "second_pair" else 0)
    start = datetime.now(timezone.utc)
    monkeypatch.setattr(sys, "argv", ["/env/bin/twig", *args])
    assert main() == 0
    finish = datetime.now(timezone.utc)
    captured = capsys.readouterr()
    assert f"{len(already_done)} verified in output" in captured.err
    assert f"{4 - len(already_done)} to search" in captured.err
    assert not previous_work.exists()
    assert already_done == {name: _sha256(output / name) for name in already_done}

    receipt_path = output / "search.json"
    published = receipt_path.read_bytes()
    receipt = json.loads(published)
    assert receipt["command"] == ["/env/bin/twig", *args]
    assert start <= datetime.fromisoformat(receipt["started_at"]) <= finish
    assert 0 <= receipt["elapsed_seconds"] <= (finish - start).total_seconds() + 0.001
    interrupted = json.loads(receipts[0].read_text())
    assert interrupted == {**initial, "status": "interrupted"}
    completed = json.loads(
        (output / "attempts" / f"{receipt['attempt_id']}.json").read_text()
    )
    assert completed["status"] == "completed"
    assert completed["started_at"] == receipt["started_at"]
    assert completed["elapsed_seconds"] >= receipt["elapsed_seconds"]
    assert completed["pairs"]["searched"] == 4 - len(already_done)

    def unexpected_search(*args):
        pytest.fail("verification must not rerun a pair")

    monkeypatch.setattr(pw, "_blast_pair", unexpected_search)
    assert main() == 0
    assert receipt_path.read_bytes() == published
    attempts = [
        json.loads(path.read_text()) for path in (output / "attempts").glob("*.json")
    ]
    assert sorted(attempt["status"] for attempt in attempts) == [
        "completed",
        "interrupted",
        "verified",
    ]


def test_plan_and_pair_receipts_are_bound_to_searched_proteins(
    panel, tmp_path, monkeypatch, capsys
):
    manifest = panel("AB")
    root = tmp_path / "original"
    with monkeypatch.context() as patch:
        patch.setattr(
            pw,
            "TemporaryDirectory",
            lambda *a, **k: pytest.fail("plan allocated scratch"),
        )
        assert _search(manifest, root, "--plan") == 0
        assert "0 from parent; 4 to search" in capsys.readouterr().out
        assert not root.exists()
    assert _search(manifest, root) == 0
    # A valid hit + receipt from another search at the same numeric indices
    # must be regenerated, even when the checksum matches its transplanted file.
    other = tmp_path / "other"
    protein = tmp_path / "B.fa"
    original = protein.read_text()
    protein.write_text(original.replace("\nM", "\nW", 1))
    assert _search(manifest, other) == 0
    protein.write_text(original)
    for name in ("hits-0-1.tsv.gz", "pair-0-1.json"):
        shutil.copyfile(other / name, root / name)
    assert _search(manifest, root, "--plan") == 0
    assert "3 verified in output; 0 from parent; 1 to search" in capsys.readouterr().out
    assert _search(manifest, root) == 0
    assert _search(manifest, root, "--plan") == 0
    assert "4 verified in output; 0 from parent; 0 to search" in capsys.readouterr().out
