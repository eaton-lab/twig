"""Compare real incremental searches against independent clean runs."""

import csv
import gzip
import json
import os
import random
import shutil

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
    for taxon, indices in (
        ("A", [0, 1, 2, 3, 4, 5]),
        ("B", [0, 1, 2, 3, 4]),
        ("C", [0, 1, 2, 3, 4, 6]),
    ):
        (tmp_path / f"{taxon}.fa").write_text(
            "".join(f">p{i} {taxon} protein\n{proteins[i]}\n" for i in indices)
        )

    def manifest(order):
        path = tmp_path / f"{order}.tsv"
        path.write_text("taxon\tpep\n" + "".join(f"{t}\t{t}.fa\n" for t in order))
        return path

    return manifest


def _search(manifest, output, extra=""):
    binary = shutil.which("diamond")
    if not binary:
        pytest.skip("requires DIAMOND")
    return main(
        f"diamond-pw --samples {manifest} -o {output} --jobs 1 --threads 1 --binary {binary} {extra}"
    )


def _hits(root):
    receipt = json.loads((root / "search.json").read_text())
    result = {}
    for hit in receipt["hits"]:
        names = tuple(receipt["samples"][hit[k]]["taxon"] for k in ("query", "target"))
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
        receipt.write_text(json.dumps(data))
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
    assert _search(expanded, child, extend + " --plan") == 0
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
    with pytest.raises(SystemExit) as exc:
        main("diamond-pw --check-only")
    assert exc.value.code == 2 and "--samples" in capsys.readouterr().err
    for option in ("-i reads.fa", "--input reads.fa", "--print-samples"):
        with pytest.raises(SystemExit) as exc:
            main(f"diamond-pw --samples {manifest} --check-only {option}")
        assert exc.value.code == 2 and option in capsys.readouterr().err
    assert main(f"diamond-pw --samples {manifest} --check-only") == 0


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
