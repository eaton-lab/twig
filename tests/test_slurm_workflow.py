"""Exercise the public Slurm templates and workers without a scheduler."""

import csv
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

import pytest

from twig.cli.main import main
from twig.seqlab import align, align_slurm
from twig.utils.provenance_schema import _atomic_json, digest_file


def _prepared(tmp_path, sequence="GCTAGG"):
    root = tmp_path / "PREP"
    table = root / "orthogroups" / "selection" / "eligible.tsv"
    table.parent.mkdir(parents=True)
    groups = ["OG1", "OG2", "OG3"]
    with table.open("w") as stream:
        stream.write("orthogroup\tbatch\tmembers\tmax_cds_bases\tsha256\n")
        for group, batch in zip(groups, (0, 0, 2), strict=True):
            path = table.parent.parent / group / "input.cds.fa"
            path.parent.mkdir()
            path.write_text(
                "".join(f">{assembly}__copy\n{sequence}\n" for assembly in "ABCD")
            )
            stream.write(f"{group}\t{batch}\t4\t{len(sequence)}\t{digest_file(path)}\n")
    _atomic_json(
        root / "prepare.json",
        {
            "orthogroups": {
                "selection": {"min_samples": 4, "eligible_sha256": digest_file(table)}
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
    ids = [f"{assembly}__copy" for assembly in "ABCD"]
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
    from twig.utils import scratch

    monkeypatch.delenv("TWIG_TMPDIR", raising=False)
    monkeypatch.setenv("SLURM_TMPDIR", str(shared))
    monkeypatch.setenv("TMPDIR", str(local))
    monkeypatch.setattr(
        scratch,
        "filesystem_type",
        lambda path: "xfs" if str(path) == str(local) else "lustre",
    )
    with align_slurm._task_hit_cache() as first, align_slurm._task_hit_cache() as second:
        assert first.parent == second.parent == local
        assert first != second
        assert first.is_dir() and second.is_dir()
    assert not first.exists() and not second.exists()
    assert not list(shared.iterdir())
    monkeypatch.setattr(scratch, "filesystem_type", lambda path: "lustre")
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
                "coverage": {"min_samples": 4},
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
    shard = out / ".slurm-inputs/task-0.json"
    original = shard.read_bytes()
    assert set(json.loads(original)["tips"]) == {groups[0]}
    shard.write_bytes(b"{}")
    assert main(f"tree-infer -o {out} --batch 0") == 1
    shard.write_bytes(original)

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
    _ready(source, groups[0])
    more = tmp_path / "extended"
    cmd = f"tree-infer -i {source} -o {more} --extend {out} --iqtree {binary} --slurm-init cpus-per-task=2"
    assert main(cmd) == 0
    assert json.loads((more / "slurm-plan.json").read_text())["batches"] == {
        "0": [groups[1]]
    }
    # Legacy array plans only had the full work list, without worker files.
    legacy = json.loads((more / "slurm-plan.json").read_text())
    del legacy["configuration"]["task_sha256"]
    _atomic_json(more / "slurm-plan.json", legacy)
    assert main(f"tree-infer -o {more} --batch 0") == 0
    with (more / "trees.tsv").open() as f:
        assert {
            r["orthogroup"]
            for r in csv.DictReader(f, delimiter="\t")
            if r["status"] == "completed"
        } == set(groups)
    assert len(json.loads((more / "run.json").read_text())["reused"]) == 2
    # Changing the fit settings must not silently reuse a tree, and a changed
    # source alignment must schedule just that family.
    bad = tmp_path / "bad"
    assert main(cmd.replace(str(more), str(bad)) + " --seed 17") == 1
    assert not bad.exists()
    path = source / "twig-post" / groups[0] / "filtered.nt.fa"
    path.write_text(path.read_text().replace("GCTAGG", "GCTAAA"))
    receipt = path.parent / "family.json"
    doc = json.loads(receipt.read_text())
    doc["files"][str(path.relative_to(source))] = doc["family"][-1] = digest_file(path)
    _atomic_json(receipt, doc)
    changed = tmp_path / "changed"
    assert (
        main(
            cmd.replace(str(more), str(changed)).replace(
                f"--extend {out}", f"--extend {more}"
            )
        )
        == 0
    )
    assert json.loads((changed / "slurm-plan.json").read_text())["batches"] == {
        "0": [groups[0]]
    }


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
    manifest.write_text("assembly\tpep\nA\tA.fa\nB\tB.fa\n")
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


def test_retry_repack(tmp_path, monkeypatch, capsys):
    _slurm(tmp_path, monkeypatch)
    prep, groups = _prepared(tmp_path)
    root = tmp_path / "first"
    assert main(f"align -i {prep} -o {root} --slurm-init") == 0
    _ready(root, "OG1")
    folder = root / "twig-post" / "OG2"
    folder.mkdir()
    stage = folder / "stages.json"
    _atomic_json(
        stage,
        {"align-pre": {"status": "failed", "error": "Invalid DIAMOND BTOP traceback"}},
    )
    _atomic_json(
        folder / "family.json",
        dict(
            family=["OG2", "failed", "unassessed", 4, "", "", ""],
            files={str(stage.relative_to(root)): digest_file(stage)},
        ),
    )
    assert main(f"align -o {root} --retry-plan") == 0
    assert "OG2\t0\talign-pre\tbtop" in capsys.readouterr().out
    retry = tmp_path / "retry"
    assert main(f"align --retry-from {root} -o {retry} --groups OG1 --slurm-init") == 1
    assert (
        main(
            f"align --retry-from {root} -o {retry} --groups OG2 OG3 --workers 1 --slurm-init"
        )
        == 0
    )
    plan = json.loads((retry / "slurm-plan.json").read_text())
    assert plan["batches"] == {"0": ["OG2"], "1": ["OG3"]}
    assert json.loads((retry / "run.json").read_text())["signature"]["retry_from"][
        "path"
    ] == str(root)


def test_btop_deletion_placeholder():
    import pytest
    from twig.seqlab.fragment_review import _trace
    from twig.utils import TwigError

    trace = _trace(0, 1, 5, 1, 8, 10, "2-_-_-Q3", [])
    assert trace.counts(0, 15) == (5, 5)
    for bad in ("2__3", "2-_3", "2_33", "2--3"):
        with pytest.raises(TwigError):
            _trace(0, 1, 5, 1, 8, 10, bad, [])


def test_retry_stage_import_and_conflict_guard(tmp_path, monkeypatch):
    import hashlib

    import pytest
    from twig.seqlab.align_retry import _seed_retry
    from twig.seqlab.alignment_checkpoint import _Checkpoints
    from twig.treelab.tree_infer import _combine_completed
    from twig.utils import TwigError

    _slurm(tmp_path, monkeypatch)
    prep, _ = _prepared(tmp_path)
    old = tmp_path / "old"
    assert main(f"align -i {prep} -o {old} --slurm-init") == 0
    sig = json.loads((old / "run.json").read_bytes())["signature"]
    stamp = {"settings": sig["settings"], "cds_sha256": "s", "parent_sha256": "p"}
    old_id = hashlib.sha256(json.dumps(sig, sort_keys=True).encode()).hexdigest()
    checks = _Checkpoints(old, "OG2", dict(stamp, run=old_id))
    for stage, file in [("align-pre", "pre.nt.fa"), ("align-cds", "aligned.nt.fa")]:
        path = old / stage / "OG2" / file
        path.parent.mkdir(parents=True)
        path.write_text(">A\nGCT\n")
        checks.save(stage, path, path, {"status": "completed"})
    folder = old / "twig-post" / "OG2"
    folder.mkdir(parents=True)
    _atomic_json(
        folder / "family.json",
        dict(
            family=["OG2", "failed", "unassessed", 0, "", "", ""], copies=[], files={}
        ),
    )
    heap = tmp_path / "heap"
    cmd = f"align --retry-from {old} -o {heap} --groups OG2 --enrichment-heap-gb 12 --slurm-init"
    assert main(cmd + " --retry-fallback joint") == 1
    assert main(cmd.replace("gb 12", "gb -1")) == 1
    assert main(cmd) == 0
    retry = json.loads((heap / "run.json").read_bytes())["signature"]
    assert retry["settings"]["align-cds"] == {
        **sig["settings"]["align-cds"],
        "enrichment-heap-gb": 12,
    }
    _seed_retry(
        heap,
        "OG2",
        dict(stamp, settings=retry["settings"]),
        retry["retry_from"],
        "larger",
    )
    assert set(
        json.loads((heap / ".align-checkpoints/OG2.json").read_bytes())["stages"]
    ) == {"align-pre"}
    new = tmp_path / "retry"
    assert (
        main(
            f"align --retry-from {old} -o {new} --retry-fallback edges --groups OG2 --slurm-init"
        )
        == 0
    )
    retry = json.loads((new / "run.json").read_bytes())["signature"]
    new_stamp = dict(stamp, settings=retry["settings"])
    _seed_retry(new, "OG2", new_stamp, retry["retry_from"], "new")
    assert len(_Checkpoints(new, "OG2", dict(new_stamp, run="new")).stages) == 2
    path.write_text("changed")
    with pytest.raises(TwigError, match="changed checkpoint"):
        _seed_retry(tmp_path / "tamper", "OG2", new_stamp, retry["retry_from"], "new")
    _ready(new, "OG2")
    families, _, owners, *_ = _combine_completed({old: sig, new: retry})
    assert families["OG2"]["decision"] != "hold" and owners["OG2"] == new
    _ready(old, "OG2")
    with pytest.raises(TwigError, match="duplicate completed"):
        _combine_completed({old: sig, new: retry})


def test_defer_after_pretrim(tmp_path, monkeypatch, capsys):
    _slurm(tmp_path, monkeypatch)
    import random
    import shutil

    if not shutil.which("diamond"):
        import pytest

        pytest.skip("requires DIAMOND")
    seq = "".join(
        random.Random(3).choices(
            "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTT ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT".split(),
            k=110,
        )
    )
    prep, _ = _prepared(tmp_path, seq)
    root = tmp_path / "DEFER"
    data = json.loads((prep / "prepare.json").read_text())
    data["samples"] = {assembly: {} for assembly in "ABCD"}
    _atomic_json(prep / "prepare.json", data)
    assert (
        main(
            f"align -i {prep} -o {root} --groups OG3 --defer-over-copies 1 --slurm-init"
        )
        == 0
    )
    assert main(f"align -o {root} --batch 2") == 0
    doc = json.loads((root / "twig-post/OG3/family.json").read_text())
    assert doc["family"][1] == "deferred"
    assert any(name.endswith("pre.nt.fa.complexity.json") for name in doc["files"])
    assert not (root / "twig-align/OG3/aligned.nt.fa").exists()
    assert main(f"align -o {root} --retry-plan") == 0
    assert "OG3" in capsys.readouterr().out
    from twig.review.live import _family
    from twig.treelab.tree_infer import _completed_plan

    item, _ = _family(root, "OG3", {"min_samples": 4})
    assert "copies 4 > 1" in item["family"]["reason"]
    signature = json.loads((root / "run.json").read_bytes())["signature"]
    families, _, _ = _completed_plan(root, signature, {})
    assert families["OG3"]["decision"] == "hold"
    retry = tmp_path / "retry"
    assert main(f"align --retry-from {root} -o {retry} --groups OG3 --slurm-init") == 0
    assert (
        "deferral_limits"
        not in json.loads((retry / "run.json").read_bytes())["signature"]
    )


@pytest.mark.parametrize("mode", [True, "indels"])
def test_copy_mask_inherits_across_slurm_retry_and_batch(tmp_path, monkeypatch, mode):
    _slurm(tmp_path, monkeypatch)
    prep, groups = _prepared(tmp_path)
    root, retry = tmp_path / "parent", tmp_path / "retry"
    value = "" if mode is True else mode
    assert (
        main(f"align -i {prep} -o {root} --selection-copy-mask {value} --slurm-init")
        == 0
    )
    assert main(f"align --retry-from {root} -o {retry} --groups OG1 --slurm-init") == 0
    for folder in (root, retry):
        sig = json.loads((folder / "run.json").read_text())["signature"]
        assert sig["selection_copy_mask"] == mode
        assert "binary:mafft" in sig["code_and_tools"]
        assert "seqlab/selection_copy_mask.py" in sig["alignment_code"]

    calls = []

    def family(item, root, **options):
        calls.append((item[0], options["selection_copy_mask"]))
        return _ready(root, item[0])

    monkeypatch.setattr(align, "_family", family)
    assert main(f"align -o {retry} --batch 0") == 0
    assert calls == [(groups[0], mode)]


@pytest.mark.parametrize(
    "policy",
    [True, "boundaries", "discontinuous", "shift", "realign", "guarded", "scan"],
)
def test_insertion_check_inherits_across_retry_and_batch(tmp_path, monkeypatch, policy):
    _slurm(tmp_path, monkeypatch)
    prep, groups = _prepared(tmp_path)
    root, retry = tmp_path / "parent", tmp_path / "retry"
    mode = "" if policy is True else policy
    assert (
        main(
            f"align -i {prep} -o {root} --selection-insertions {mode} --selection-copy-mask indels --slurm-init"
        )
        == 0
    )
    assert main(f"align --retry-from {root} -o {retry} --groups OG1 --slurm-init") == 0
    for folder in (root, retry):
        sig = json.loads((folder / "run.json").read_text())["signature"]
        assert sig["selection_insertions"] == policy
        assert sig["selection_copy_mask"] == "indels"
        assert "seqlab/insertion_homology.py" in sig["alignment_code"]
        assert "seqlab/insertion_boundaries.py" in sig["alignment_code"]
        assert "seqlab/pair_guard.py" in sig["alignment_code"]
    calls = []

    def family(item, root, **options):
        calls.append(
            (item[0], options["selection_insertions"], options["selection_copy_mask"])
        )
        return _ready(root, item[0])

    monkeypatch.setattr(align, "_family", family)
    assert main(f"align -o {retry} --batch 0") == 0
    assert calls == [(groups[0], policy, "indels")]
