"""Test offline report export with portable paths, including historical receipts."""

import hashlib
import json
import zipfile
from html.parser import HTMLParser

import pytest

from twig.cli.subcommands import get_parser_hgt_evidence
from twig.hgt.hgt_evidence import run_hgt_evidence
from twig.hgt.progress import _phase, _run_items
from twig.utils import TwigError


def _block(root):
    root.mkdir()
    files = {
        "windows.tsv": "assembly\tcontig\tlo\thi\torientation\tinner_start1\tinner_end1\tfasta\nA\tc\t1\t8\t+\t2\t7\t/private/dna\n",
        "search-inputs.tsv": "assembly\tpep\tpep_sha256\tparent_map\tparent_sha256\nA\t/private/pep\tabc\t/private/map\tdef\n",
        "neighbor-trees.tsv": "query\tassembly\tgene\trole\ttips\tsamples\tdonor_tips\tfinding\tsh_local\tprotein\tsplit_tips\ttree\nq01\tA\tx\tfocal\t4\t3\t1\tsupported_affinity\t0.98\tp1\ta,b\ttrees/q01/tree.nwk\nq02\tA\ty\tneighbor\t0\t0\t0\tno_linked_protein\t\t\t\t\n",
        "models.tsv": "assembly\tgene\trole\tstart1\tend1\n",
        "chain-gaps.tsv": "query\ttarget\n",
        "dna-segments.tsv": "query\ttarget\n",
        "boundaries.tsv": "query\ttarget\n",
        "brackets.tsv": "assembly\n",
        "trees/q01/tree.nwk": "((a:.1,b:.1)0.98:.1,c:.1,d:.1);\n",
        "trees/q01/aligned.fa": ">a\nMEL\n>b\nM-L\n>c\nMAS\n>d\nIAS\n",
        "trees/q01/tips.tsv": "tip\tassembly\tgene\tprotein\na\tA\tx\tp1\nb\tB\ty\tp2\nc\tC\tz\tp3\nd\tD\tw\tp4\n",
        "trees/q02/tips.tsv": "tip\tassembly\n",
        "commands.jsonl": '["/private/exe"]\n',
    }
    for k, v in files.items():
        p = root / k
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(v)
    stats = dict(
        affinity_assembly="B",
        neighborhood="<locus>",
        min_coverage=65,
        min_identity=40,
        copies_per_assembly=3,
        samples="/private/list",
    )
    (root / "run.json").write_text(
        json.dumps(
            dict(
                settings=stats,
                versions={"FastTree": "2"},
                checksums={
                    k: hashlib.sha256(v.encode()).hexdigest() for k, v in files.items()
                },
            )
        )
    )


def _export(root, out, *extra):
    run_hgt_evidence(
        get_parser_hgt_evidence().parse_args(
            ["--export-report", str(root), "-o", str(out), *extra]
        )
    )


class _Links(HTMLParser):
    def handle_starttag(self, tag, attrs):
        for k, v in attrs:
            if k in ("href", "src"):
                self.links.append(v)


def test_cli_exports_an_offline_reproducible_report(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("PATH", "")
    root, out = tmp_path / "old", tmp_path / "one.zip"
    _block(root)
    _export(root, out)
    assert capsys.readouterr().out.strip() == str(out)
    with zipfile.ZipFile(out) as z:
        html = z.read("index.html").decode()
        assert "Gene queries 2 · Trees inferred 1" in html and "&lt;locus&gt;" in html
        assert "Print / Save PDF" in html and "no linked protein" in html
        links = _Links()
        links.links = []
        links.feed(html)
        assert set(links.links) <= set(z.namelist())
        assert "/private" not in "".join(z.read(k).decode() for k in z.namelist())
        for line in z.read("SHA256SUMS").decode().splitlines():
            digest, k = line.split("  ", 1)
            assert hashlib.sha256(z.read(k)).hexdigest() == digest
        assert (
            z.read("trees/q01/aligned.fa")
            == (root / "trees/q01/aligned.fa").read_bytes()
        )
    with pytest.raises(TwigError, match="new .*(ZIP|zip)"):
        _export(root, out)
    relocated = root.rename(tmp_path / "relocated")
    second = tmp_path / "two.zip"
    _export(relocated, second)
    assert out.read_bytes() == second.read_bytes()


def test_changed_missing_or_unsafe_evidence_leaves_no_archive(tmp_path):
    root, out = tmp_path / "run", tmp_path / "out.zip"
    _block(root)
    p = root / "trees/q01/aligned.fa"
    p.write_text("changed")
    with pytest.raises(TwigError, match="checksum mismatch"):
        _export(root, out)
    assert not out.exists()
    p.unlink()
    with pytest.raises(TwigError, match="Missing"):
        _export(root, out)
    with pytest.raises(TwigError, match="Omit analysis"):
        _export(root, out, "--min-coverage", "65")
    assert not out.exists()


def test_failed_phase_records_error_and_time(tmp_path):
    with pytest.raises(TwigError):
        with _phase(tmp_path, "search", samples=2):
            raise TwigError("search failed")
    started, failed = map(
        json.loads, (tmp_path / "progress.jsonl").read_text().splitlines()
    )
    assert started["status"] == "started"
    assert failed["status"] == "failed" and failed["error"] == "search failed"
    assert failed["elapsed_seconds"] >= 0 and failed["samples"] == 2


def test_item_logs_are_in_completion_order_but_outputs_are_in_input_order(tmp_path):
    from threading import Event

    second_finished = Event()

    def work(name):
        if name == "a":
            assert second_finished.wait(5)
        else:
            second_finished.set()
        return name

    assert _run_items(tmp_path, "search", 2, {"a": "a", "b": "b"}, work) == ["a", "b"]
    events = [
        json.loads(line)
        for line in (tmp_path / "progress.jsonl").read_text().splitlines()
    ]
    assert {e["item"] for e in events if e["status"] == "progress"} == {"a", "b"}
    assert [e["completed"] for e in events if e["status"] == "progress"] == [1, 2]


def test_rejects_unsafe_tree_path_even_with_a_valid_table_digest(tmp_path):
    root, out = tmp_path / "block", tmp_path / "out.zip"
    _block(root)
    path = root / "neighbor-trees.tsv"
    path.write_text(
        path.read_text().replace("trees/q01/tree.nwk", "../private/tree.nwk")
    )
    receipt = json.loads((root / "run.json").read_text())
    receipt["checksums"][path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    (root / "run.json").write_text(json.dumps(receipt))
    with pytest.raises(TwigError, match="Invalid query or tree path"):
        _export(root, out)
    assert not out.exists()


def _cache(folder, root, tree):
    folder.mkdir()
    q = "q01"
    (folder / "q01.treefile").write_text(tree)

    def dig(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()

    receipt = dict(
        version="example",
        input_alignments={q: dig(root / "trees/q01/aligned.fa")},
        tip_maps={q: dig(root / "trees/q01/tips.tsv")},
        checksums={"q01.treefile": dig(folder / "q01.treefile")},
        methods={
            q: dict(model="LG+G4", ufboot=1000, sh_alrt=1000, seed=12345, threads=1)
        },
    )
    (folder / "verification.json").write_text(json.dumps(receipt))


@pytest.mark.parametrize(
    ("tree", "same", "alrt", "boot"),
    [
        (
            "(a,b,(c,d)0/88);",
            "1",
            "0.0",
            "88.0",
        ),  # support is on the complementary side
        ("(a,b,(c,d));", "1", "", ""),  # a real, unlabeled split
        ("(a,c,(b,d)99/100);", "0", "", ""),
    ],
)
def test_reuse_compares_exact_unrooted_split_and_draws_both_trees(
    tmp_path, monkeypatch, tree, same, alrt, boot
):
    import csv
    import io

    root, cache, out = tmp_path / "run", tmp_path / "iq", tmp_path / "out.zip"
    _block(root)
    _cache(cache, root, tree)
    monkeypatch.setenv("PATH", "")
    _export(root, out, "--iqtree-results", str(cache))
    with zipfile.ZipFile(out) as z:
        rows = list(
            csv.DictReader(
                io.StringIO(z.read("iqtree-validation/split-comparison.tsv").decode()),
                delimiter="\t",
            )
        )
        assert len(rows) == 1
        assert (
            rows[0]["IQTREE_same_split"],
            rows[0]["IQTREE_SH_aLRT"],
            rows[0]["IQTREE_UFBoot"],
            rows[0]["shared_aa_columns"],
        ) == (same, alrt, boot, "2")
        assert {"trees/q01/fasttree.html", "trees/q01/iqtree.html"} <= set(z.namelist())
        assert "trees/q02/fasttree.html" not in z.namelist()
        assert b"A | x [query]" in z.read("trees/q01/fasttree.html")
        assert b"B | y" in z.read("trees/q01/iqtree.html")
        assert b"0.98" in z.read("trees/q01/fasttree.html")
        if alrt == "0.0":
            assert b"0/88" in z.read("trees/q01/iqtree.html")


def test_rejects_stale_iq_inputs_and_changed_tree(tmp_path):
    root, cache, out = tmp_path / "run", tmp_path / "cache", tmp_path / "out.zip"
    _block(root)
    _cache(cache, root, "(a,b,(c,d)100/100);")
    receipt = cache / "verification.json"
    original = receipt.read_bytes()
    data = json.loads(original)
    data["input_alignments"]["q01"] = "different"
    receipt.write_text(json.dumps(data))
    with pytest.raises(TwigError, match="different alignment"):
        _export(root, out, "--iqtree-results", str(cache))
    receipt.write_bytes(original)
    (cache / "q01.treefile").write_text("altered")
    with pytest.raises(TwigError, match="changed IQ-TREE"):
        _export(root, out, "--iqtree-results", str(cache))
    assert not out.exists()


def test_runs_real_iqtree_when_installed(tmp_path):
    import csv
    import io
    import random
    import shutil

    if not shutil.which("iqtree2"):
        pytest.skip("optional IQ-TREE executable unavailable")
    root, out = tmp_path / "run", tmp_path / "new.zip"
    _block(root)
    rng = random.Random(42)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"

    def mutate(seq, rate):
        return "".join(rng.choice(alphabet) if rng.random() < rate else x for x in seq)

    ancestor = "".join(rng.choices(alphabet, k=140))
    distant = mutate(ancestor, 0.65)
    alignment = root / "trees/q01/aligned.fa"
    alignment.write_text(
        "".join(
            f">{k}\n{mutate(s,0.13)}\n"
            for k, s in zip("abcd", (ancestor, ancestor, distant, distant))
        )
    )
    receipt = root / "run.json"
    data = json.loads(receipt.read_text())
    data["checksums"]["trees/q01/aligned.fa"] = hashlib.sha256(
        alignment.read_bytes()
    ).hexdigest()
    receipt.write_text(json.dumps(data))
    _export(root, out, "--validate-iqtree", "q01")
    with zipfile.ZipFile(out) as z:
        r = next(
            csv.DictReader(
                io.StringIO(z.read("iqtree-validation/split-comparison.tsv").decode()),
                delimiter="\t",
            )
        )
        assert (
            r["IQTREE_same_split"] == "1" and r["IQTREE_SH_aLRT"] and r["IQTREE_UFBoot"]
        )
        z.extractall(tmp_path / "extracted")
    _export(
        root,
        tmp_path / "replayed.zip",
        "--iqtree-results",
        str(tmp_path / "extracted/iqtree-validation"),
    )
    with zipfile.ZipFile(tmp_path / "replayed.zip") as replay, zipfile.ZipFile(
        out
    ) as fresh:
        for name in [
            "iqtree-validation/q01.treefile",
            "iqtree-validation/split-comparison.tsv",
            "trees/q01/iqtree.html",
        ]:
            assert replay.read(name) == fresh.read(name)


def test_ordinary_export_retains_validated_block_evidence(tmp_path, monkeypatch):
    root = tmp_path / "block"
    _block(root)
    cache = root / "iqtree-validation"
    _cache(cache, root, "(a,b,(c,d)0/88);")
    receipt = root / "run.json"
    data = json.loads(receipt.read_text())
    for p in cache.iterdir():
        data["checksums"][p.relative_to(root).as_posix()] = hashlib.sha256(
            p.read_bytes()
        ).hexdigest()
    receipt.write_text(json.dumps(data))
    monkeypatch.setenv("PATH", "")
    out = tmp_path / "auto.zip"
    _export(root, out)
    with zipfile.ZipFile(out) as z:
        assert "trees/q01/iqtree.html" in z.namelist()
    (cache / "verification.json").write_text("{}")
    with pytest.raises(TwigError, match="checksum mismatch"):
        _export(root, tmp_path / "bad.zip")
