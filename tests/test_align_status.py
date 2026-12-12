"""Read Slurm alignment progress without modifying the run."""

from twig.cli.main import main
from twig.seqlab import align_status
from twig.utils.activity import _working
from twig.utils.provenance_schema import _atomic_json, digest_file


def test_align_status_reports_partial_and_finalized_runs(tmp_path, capsys):
    root = tmp_path / "aligned"
    receipts = root / ".slurm-batches"
    receipts.mkdir(parents=True)
    plan = root / "slurm-plan.json"
    batches = {
        "0": ["OG1", "OG2"],
        "2": ["OG3"],
        "4": ["OG4"],
        "5": ["OG5"],
        "7": ["OG6"],
    }
    _atomic_json(plan, {"command": "align", "batches": batches})
    success = {"plan_sha256": digest_file(plan)}
    _atomic_json(receipts / "0.json", success)
    _atomic_json(receipts / "2.align.json", {"status": "running"})
    _atomic_json(receipts / "4.align.json", {"status": "failed"})
    _atomic_json(receipts / "5.align.json", {"status": "running"})
    cmd = f"align -o {root} --status"

    with _working(root, "OG3"):
        before = {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
        assert main(cmd) == 0
        assert {p: p.read_bytes() for p in root.rglob("*") if p.is_file()} == before
    out = capsys.readouterr().out
    assert (
        "Batches: 1/5 complete | 1 active | 0 queued | 1 failed or interrupted"
        " | 1 started without completion | 1 not started"
    ) in out
    assert "Families: 2/6 in completed batches | 1 active" in out
    assert "Batches to retry: 4" in out
    assert "Finalization: waiting for batches" in out

    for batch in batches:
        _atomic_json(receipts / f"{batch}.json", success)
    assert main(cmd) == 0
    assert "Finalization: ready to finalize" in capsys.readouterr().out
    marker = root / ".slurm-finalized.json"
    assert not marker.exists()
    _atomic_json(marker, success)
    assert main(cmd) == 0
    assert "Finalization: published" in capsys.readouterr().out


def test_align_status_requires_slurm_project(tmp_path, capsys):
    assert main(f"align -o {tmp_path} --status") == 1
    assert "Initialize" in capsys.readouterr().err
    assert main(f"align -o {tmp_path} --batch 1 --status") == 1
    assert "Use twig align -o DIR --status" in capsys.readouterr().err
    assert not list(tmp_path.iterdir())


def test_align_status_uses_slurm_when_worker_locks_are_invisible(
    tmp_path, monkeypatch, capsys
):
    (tmp_path / "logs").mkdir()
    (tmp_path / "logs/align-100_0.log").touch()
    (tmp_path / ".running").mkdir()
    (tmp_path / ".running/OG1").touch()
    (tmp_path / ".running/OG2").touch()
    _atomic_json(
        tmp_path / "slurm-plan.json",
        {"command": "align", "batches": {"0": ["OG1"], "2": ["OG2"]}},
    )
    monkeypatch.setattr(
        align_status.subprocess,
        "check_output",
        lambda *a, **k: "100|0|RUNNING\n100|2|PENDING\n99|2|RUNNING\n",
    )
    assert main(f"align -o {tmp_path} --status") == 0
    out = capsys.readouterr().out
    assert "0/2 complete | 1 active | 1 queued" in out
    assert "0/2 in completed batches | 1 active" in out
