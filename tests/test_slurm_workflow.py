"""Exercise the public Slurm templates and workers without a scheduler."""

import csv
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

from twig.cli.main import main
from twig.seqlab import align, align_slurm
from twig.utils.provenance_schema import _atomic_json, digest_file


def _prepared(tmp_path):
    root = tmp_path / "PREP"
    table = root / "orthogroups" / "selection" / "eligible.tsv"
    table.parent.mkdir(parents=True)
    groups = ["OG1", "OG2", "OG3"]
    with table.open("w") as stream:
        stream.write("orthogroup\tbatch\tmembers\tmax_cds_bases\tsha256\n")
        for group, batch in zip(groups, (0, 0, 2), strict=True):
            path = table.parent.parent / group / "input.cds.fa"
            path.parent.mkdir()
            path.write_text("".join(f">{taxon}__copy\nGCTAGG\n" for taxon in "ABCD"))
            stream.write(f"{group}\t{batch}\t4\t6\t{digest_file(path)}\n")
    _atomic_json(
        root / "prepare.json",
        {
            "orthogroups": {
                "selection": {"min_taxa": 4, "eligible_sha256": digest_file(table)}
            }
        },
    )
    return root, groups


def _slurm(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    sbatch = bin_dir / "sbatch"
    sbatch.write_text(f"""#!/usr/bin/env bash
set -eu
test "$1" = --test-only
test -d logs
printf '%s\\n' "$2" >> {tmp_path / "checks"}
bash -n "$2"
if grep -q '^#SBATCH --account=invalid$' "$2"; then
    echo 'Invalid account or account/partition combination' >&2
    exit 1
fi
""")
    sbatch.chmod(0o755)
    mafft = bin_dir / "mafft"
    mafft.write_text("#!/bin/sh\nexit 0\n")
    mafft.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")


def _ready(root, group):
    folder = root / "twig-post" / group
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "filtered.nt.fa"
    ids = [f"{taxon}__copy" for taxon in "ABCD"]
    path.write_text("".join(f">{pid}\nGCTAGG\n" for pid in ids))
    rel, sha = str(path.relative_to(root)), digest_file(path)
    doc = dict(
        files={rel: sha},
        family=[group, "completed", "eligible", 4, 4, rel, sha],
        copies=[[group, pid, pid[0], "retained", "retained"] for pid in ids],
    )
    _atomic_json(folder / "family.json", doc)
    return doc["family"], doc["copies"]


def test_slurm_hit_cache_uses_only_private_local_scratch(tmp_path, monkeypatch):
    shared, local = tmp_path / "shared", tmp_path / "local"
    for directory in (shared, local):
        directory.mkdir()
    monkeypatch.setenv("SLURM_TMPDIR", str(shared))
    monkeypatch.setenv("TMPDIR", str(local))
    monkeypatch.setattr(
        subprocess,
        "check_output",
        lambda cmd, **kw: "xfs" if cmd[-1] == str(local) else "lustre",
    )
    with align_slurm._task_hit_cache() as first, align_slurm._task_hit_cache() as second:
        assert first.parent == second.parent == local
        assert first != second
        assert first.is_dir() and second.is_dir()
    assert not first.exists() and not second.exists()
    assert not list(shared.iterdir())
    monkeypatch.setattr(subprocess, "check_output", lambda *a, **k: "lustre")
    with align_slurm._task_hit_cache() as cache:
        assert cache is None


def test_align_slurm_validates_resumes_and_publishes_once(
    tmp_path, monkeypatch, capsys
):
    _slurm(tmp_path, monkeypatch)
    prepared, groups = _prepared(tmp_path)
    failed = tmp_path / "invalid"
    assert main(f"align -i {prepared} -o {failed} --slurm-init account=invalid") == 1
    assert "Invalid account" in capsys.readouterr().err
    assert (failed / "align.sbatch").is_file()
    mismatch = tmp_path / "missing-batch"
    assert main(f"align -i {prepared} -o {mismatch} --slurm-init array=0") == 1
    assert "each planned batch exactly once" in capsys.readouterr().err
    assert not mismatch.exists()
    out = tmp_path / "ALIGN"
    assert (
        main(
            f"align -i {prepared} -o {out} --slurm-init account=eaton,array=0,2%2,cpus-per-task=2"
        )
        == 0
    )
    template = (out / "align.sbatch").read_text()
    assert "--array=0,2%2" in template and "--output=logs/align-%A_%a.log" in template
    assert '--batch "$SLURM_ARRAY_TASK_ID"' in template
    assert (out / "batches.tsv").read_text() == "batch\tloci\n0\t2\n2\t1\n"
    assert not (out / "twig-post").exists()
    assert not (out / "families.tsv").exists()
    assert main(f"align -o {out} --finalize") == 1

    attempts = []

    def family(item, root, **_):
        group = item[0]
        attempts.append(group)
        if group == groups[0] and attempts.count(group) == 1:
            return [group, "failed"], []
        return _ready(root, group)

    monkeypatch.setattr(align, "_family", family)
    assert main(f"align -o {out} --batch 0") == 1
    assert not (out / ".slurm-batches/0.json").exists()
    assert main(f"align -o {out} --batch 2") == 0
    assert not (out / "families.tsv").exists()
    assert main(f"align -o {out} --batch 0") == 0
    with (out / "families.tsv").open() as stream:
        assert [
            row["orthogroup"] for row in csv.DictReader(stream, delimiter="\t")
        ] == groups
    end = (out / ".slurm-finalized.json").read_bytes()
    assert main(f"align -o {out} --batch 0") == 0
    assert main(f"align -o {out} --finalize") == 0
    assert (out / ".slurm-finalized.json").read_bytes() == end
    assert attempts.count(groups[2]) == 1
    assert len((tmp_path / "checks").read_text().splitlines()) == 2


def test_tree_slurm_freezes_sources_and_finalizes_concurrently(tmp_path, monkeypatch):
    _slurm(tmp_path, monkeypatch)
    prepared, groups = _prepared(tmp_path)
    source = tmp_path / "ALIGNED"
    source.mkdir()
    _atomic_json(
        source / "run.json",
        {
            "signature": {
                "prepared": str(prepared),
                "coverage": {"min_taxa": 4},
                "groups": groups,
            }
        },
    )
    for group in (groups[0], groups[2]):
        _ready(source, group)
    binary = tmp_path / "fake-iqtree"
    binary.write_text("""#!/usr/bin/env python3
from pathlib import Path
import sys
if '--version' in sys.argv:
    print('fixture IQ-TREE')
else:
    assert 'GCTAGG' in Path('input.fa').read_text()
    Path('ml.treefile').write_text('((T000001,T000002),T000003,T000004);')
""")
    binary.chmod(0o755)
    out = tmp_path / "TREES"
    assert (
        main(
            f"tree-infer -i {source} -o {out} --iqtree {binary} --slurm-init cpus-per-task=2"
        )
        == 0
    )
    assert (out / "batches.tsv").read_text() == "batch\tloci\n0\t1\n2\t1\n"
    template = (out / "tree-infer.sbatch").read_text()
    assert (
        "--array=0,2" in template and "--output=logs/tree-infer-%A_%a.log" in template
    )
    assert not (out / "families").exists()
    # Align may finish or change later. This run reads its initialization snapshot.
    _ready(source, groups[1])
    (source / "twig-post" / groups[0] / "filtered.nt.fa").unlink()

    def execute(batch):
        return subprocess.run(
            ["twig", "tree-infer", "-o", str(out), "--batch", str(batch)],
            capture_output=True,
            text=True,
            check=True,
        )

    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(execute, (0, 2)))
    with (out / "trees.tsv").open() as stream:
        assert [r["orthogroup"] for r in csv.DictReader(stream, delimiter="\t")] == [
            groups[0],
            groups[2],
        ]
    assert json.loads((out / "run.json").read_text())["status"] == "completed"
    assert json.loads((out / "run.json").read_text())["threads"] == 2
    assert (out / ".slurm-finalized.json").is_file()


def test_diamond_slurm_reuses_pairs_and_seals_normal_search(
    tmp_path, monkeypatch, capsys
):
    from twig.seqlab import diamond_pw, diamond_slurm
    from twig.seqlab.diamond_pw import _hit_index

    _slurm(tmp_path, monkeypatch)
    binary = tmp_path / "diamond"
    binary.write_text("#!/bin/sh\nprintf 'diamond fixture\\n'\n")
    binary.chmod(0o755)
    manifest = tmp_path / "samples.tsv"
    manifest.write_text("taxon\tpep\nA\tA.fa\nB\tB.fa\n")
    for name in ("A", "B"):
        (tmp_path / f"{name}.fa").write_text(">copy\nMAK\n")
    out = tmp_path / "search"
    assert (
        main(
            f"diamond-pw -i {manifest} -o {out} --binary {binary} "
            "--batches 2 --slurm-init account=eaton cpus-per-task=4"
        )
        == 0
    )
    assert (out / "batches.tsv").read_text() == "batch\tpairs\n0\t2\n1\t2\n"
    assert (
        "--output=logs/diamond-pw-%A_%a.log" in (out / "diamond-pw.sbatch").read_text()
    )
    assert not (out / "search.json").exists()
    (tmp_path / "A.fa").unlink()

    monkeypatch.setattr(
        diamond_slurm, "_databases", lambda *args: {i: i for i in args[-1]}
    )
    attempted = []

    def blast(_binary, query, target, path, _args):
        pair = int(query.stem.removeprefix("sample")), target
        attempted.append(pair)
        if pair == (1, 0) and attempted.count(pair) == 1:
            raise ValueError("interrupted fixture pair")
        import gzip

        with gzip.open(path, "wt") as stream:
            stream.write("0\t0\t44\n")

    monkeypatch.setattr(diamond_slurm, "_blast_pair", blast)
    assert main(f"diamond-pw -o {out} --batch 0") == 1
    assert (out / "pair-0-0.json").is_file()
    before = {p: p.read_bytes() for p in out.rglob("*") if p.is_file()}
    capsys.readouterr()
    with monkeypatch.context() as patch:

        def no_hash(path):
            raise AssertionError(f"Status must not hash hit files: {path}")

        patch.setattr(diamond_pw, "_sha256", no_hash)
        assert main(f"diamond-pw -o {out} --status") == 0
    assert {p: p.read_bytes() for p in out.rglob("*") if p.is_file()} == before
    progress = capsys.readouterr().out
    assert "Directed pairs: 1/4 recorded (25.0%) | 3 remaining" in progress
    assert "Batches with all pairs recorded: 0/2" in progress
    assert "Finalization: waiting for batches" in progress
    assert main(f"diamond-pw -o {out} --finalize") == 1
    assert "Directed pairs: 1/4 recorded" in capsys.readouterr().err
    assert not (out / "search.json").exists()
    assert main(f"diamond-pw -o {out} --batch 1") == 0
    assert not (out / "search.json").exists()
    assert main(f"diamond-pw -o {out} --batch 0") == 0
    doc = json.loads((out / "search.json").read_text())
    assert set(_hit_index(doc)) == {(0, 0), (0, 1), (1, 0), (1, 1)}
    assert doc["command"][1] == "diamond-pw"
    assert all(digest_file(out / row["path"]) == row["sha256"] for row in doc["hits"])
    assert attempted.count((0, 0)) == 1
    assert attempted.count((1, 0)) == 2
    capsys.readouterr()
    assert main(f"diamond-pw -o {out} --status") == 0
    progress = capsys.readouterr().out
    assert "Directed pairs: 4/4 recorded (100.0%) | 0 remaining" in progress
    assert "Finalization: published" in progress
    assert main(f"diamond-pw -o {out} --finalize") == 0
    printed = capsys.readouterr()
    assert printed.out.splitlines() == [str(out / "search.json")]
    assert "Directed pairs: 4/4 recorded" in printed.err
