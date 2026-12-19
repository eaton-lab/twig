"""Check manual status and publication with a pinned two-sample Slurm plan."""

import gzip
import json

import pytest

from twig.cli.main import main
from twig.seqlab.diamond_slurm import _key
from twig.utils.provenance_schema import digest_file


@pytest.mark.parametrize("no_self", [False, True])
def test_manual_finalize_progress(tmp_path, capsys, no_self):
    samples = tmp_path / "samples.tsv"
    samples.write_text("assembly\tpep\nA\tA.fa\nB\tB.fa\n")
    for s in "AB":
        (tmp_path / f"{s}.fa").write_text(">p\nMKW\n")
    binary = tmp_path / "diamond"
    binary.write_text("#!/bin/sh\necho 'diamond v-test'\n")
    binary.chmod(0o755)
    root = tmp_path / "run"
    init = (
        f"diamond-pw -i {samples} -o {root} --binary {binary} --batches 2 --slurm-init"
    )
    assert main(init + (" --no-self" if no_self else "")) == 0
    plan = json.loads((root / "slurm-plan.json").read_text())
    cfg = plan["configuration"]
    subdir = root / "hits" if cfg["search"].get("nested_hits") else root
    pairs = [p for batch in plan["batches"].values() for p in batch]
    total = len(pairs)
    finalize = f"diamond-pw -o {root} --finalize"

    def progress(n, exit_code):
        capsys.readouterr()
        assert main(finalize) == exit_code
        captured = capsys.readouterr()
        assert (
            f"Directed pairs: {n}/{total} recorded ({n / total:.1%}) | {total - n} remaining"
            in captured.err
        )
        return captured

    progress(0, 1)
    for pos, (i, j) in enumerate(pairs):
        path = subdir / f"hits-{i}-{j}.tsv.gz"
        path.write_bytes(gzip.compress(b""))
        receipt = subdir / f"pair-{i}-{j}.json"
        row = dict(
            query=i,
            target=j,
            path=path.relative_to(root).as_posix(),
            sha256=digest_file(path),
            search_key=_key(i, j, cfg),
        )
        if pos == 0:
            progress(0, 1)  # A hit table without a receipt is still in flight.
            receipt.write_text(json.dumps({**row, "search_key": "wrong"}))
            progress(0, 1)
        receipt.write_text(json.dumps(row))
        if pos == 0:
            progress(1, 1)
    assert "Unfinished Slurm batches" in progress(total, 1).err
    assert not (root / "search.json").exists()
    for batch in plan["batches"]:
        (root / ".slurm-batches" / f"{batch}.json").write_text(
            json.dumps({"plan_sha256": digest_file(root / "slurm-plan.json")})
        )
    original_receipt = receipt.read_bytes()
    receipt.unlink()
    assert "missing or invalid pair results" in progress(total - 1, 1).err
    receipt.write_bytes(original_receipt)
    original = path.read_bytes()
    path.write_bytes(b"damaged")
    assert "Missing verified DIAMOND pair" in progress(total, 1).err
    assert not (root / "search.json").exists()
    path.write_bytes(original)
    result = root / "search.json"
    assert str(result) in progress(total, 0).out
    first = result.read_bytes()
    progress(total, 0)
    assert result.read_bytes() == first
    result.unlink()
    capsys.readouterr()
    assert main(f"diamond-pw -o {root} --status") == 0
    assert "Finalization: search.json missing" in capsys.readouterr().out
    progress(total, 0)
    assert len(json.loads(result.read_text())["hits"]) == total
