"""Regressions for study coverage, resumable evidence and independent input pins."""

import json
from argparse import Namespace
from pathlib import Path

import pytest

from twig.review.live import _LiveReview
from twig.seqlab import align
from twig.seqlab.alignment_checkpoint import _Checkpoints
from twig.seqlab.shared_core import _assess_core
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file


def test_window_requires_same_copies_and_outgroup():
    policy = {
        "coverage_groups": {
            "out": {"min_samples": 1, "samples": ["O"]},
            "ingroup": {"min_samples": 2, "samples": ["A", "B"]},
        }
    }
    samples = {"o": "O", "a": "A", "b": "B", "a2": "A"}
    seq = {n: "V" * 30 + "-" * 30 for n in samples}
    assert _assess_core(seq, samples, set(seq), policy)["status"] == "pass"
    seq["o"] = "-" * 30 + "V" * 30
    obs = _assess_core(seq, samples, set(seq), policy)
    assert (
        obs["status"] == "warning"
        and obs["failed_groups"] == ["out"]
        and obs["outside"] == ["o"]
    )
    seq["o"] = seq["a"]
    seq["b"] = "X" * 60
    assert _assess_core(seq, samples, set(seq), policy)["failed_groups"] == ["ingroup"]
    assert (
        _assess_core({"s": "V" * 24}, {"s": "S"}, {"s"}, {"min_samples": 1})["status"]
        == "warning"
    )


def test_independent_input_pins(tmp_path, monkeypatch):
    prep = tmp_path / "prepared"
    prep.mkdir()
    pep = tmp_path / "ref.fa"
    pep.write_text(">g\nML\n")

    def bind_ref():
        ref = {"path": str(pep), "sha256": digest_file(pep)}
        _atomic_json(
            prep / "prepare.json", {"external_reference": {"files": {"pep": ref}}}
        )
        return ref

    ref = bind_ref()
    selection = ["a" * 64]
    monkeypatch.setattr(
        align,
        "_load_panel",
        lambda *a, **k: ({"OG1": None}, {"min_samples": 1}, [], selection[0]),
    )
    monkeypatch.setattr(align, "_run_panel", lambda *a, **k: [])
    profile = tmp_path / "profile.json"
    _atomic_json(
        profile,
        {
            "schema_version": 1,
            "stages": {"align-pre": {"trim-method": "homolog-blocks"}},
        },
    )
    args = Namespace(
        prepared=prep,
        output=tmp_path / "out",
        workers=1,
        timeout=None,
        settings=profile,
        resume=False,
    )
    align.run_align(args)
    sig = json.loads((args.output / "run.json").read_text())["signature"]
    assert (
        sig["selection_sha256"] == selection[0] and sig["external_reference_pep"] == ref
    )
    args.resume = True
    selection[0] = "b" * 64
    with pytest.raises(TwigError, match="different inputs"):
        align.run_align(args)
    selection[0] = sig["selection_sha256"]
    pep.write_text(">g\nMP\n")
    with pytest.raises(TwigError, match="protein checksum"):
        align.run_align(args)
    bind_ref()
    with pytest.raises(TwigError, match="different inputs"):
        align.run_align(args)


@pytest.mark.parametrize("damage", ["truncated", "sidecar", "identity", None])
def test_pinned_stage_and_suffix(tmp_path, damage):
    d = tmp_path / "first" / "G"
    d.mkdir(parents=True)
    target = tmp_path / "again" / "G"
    target.mkdir(parents=True)
    c = _Checkpoints(tmp_path, "G", "identity")
    rc = {"status": "completed", "seconds": 1}
    for stage, basename in (("align-pre", "pre.fa"), ("align-cds", "raw.fa")):
        f = d / basename
        f.write_text(">a\nGTC\n")
        (d / (basename + ".evidence")).write_text("evidence")
        assert c.restore(stage, f, f) is None
        c.save(stage, f, f, rc)
    if damage == "truncated":
        (d / "pre.fa").write_text(">")
    if damage == "sidecar":
        (d / "pre.fa.evidence").unlink()
    c = _Checkpoints(tmp_path, "G", "changed" if damage == "identity" else "identity")
    for stage, basename in (("align-pre", "pre.fa"), ("align-cds", "raw.fa")):
        p = target / basename
        assert bool(c.restore(stage, p, p)) == (damage is None)
        assert p.is_file() == (damage is None)


def test_live_warning_keeps_tree_decision(tmp_path):
    from test_live_review import _args, _completed, G1

    args = _args(tmp_path)
    root = args.align[0]
    _completed(root, G1)
    evidence = root / "twig-pre" / G1 / "pre.nt.fa.shared-core.json"
    evidence.parent.mkdir(parents=True)
    obj = {
        "status": "warning",
        "reasons": ["copies_cover_different_regions"],
        "outside": ["A__copy"],
    }
    _atomic_json(evidence, obj)
    file = root / "twig-post" / G1 / "family.json"
    doc = json.loads(file.read_text())
    doc["files"][str(evidence.relative_to(root))] = digest_file(evidence)
    _atomic_json(file, doc)
    session = _LiveReview(args)
    row = next(r for r in session._queue([])["groups"] if r["id"] == G1)
    assert (
        row["decision"] == "baseline"
        and row["flagged"]
        and row["flagged_sequences"] == 0
    )
    assert "weak_shared_core" in row["issues"] and row["shared_core"] == obj


def test_unavailable_guide_keeps_original(tmp_path, monkeypatch):
    from twig.seqlab import shared_core

    source = tmp_path / "pre.fa"
    source.write_text(">A__a\nGCTGCT\n>B__b\nATGATG\n")
    before = digest_file(source)

    def failed(*args):
        raise TwigError("guide executable failed")

    monkeypatch.setattr(shared_core, "_protein_msa", failed)
    result = shared_core._write_core(source, {"min_samples": 2})
    assert result["status"] == "unassessed" and result["reasons"] == [
        "guide_unavailable"
    ]
    assert digest_file(source) == before


def test_disconnected_worker_stops_its_process_group(tmp_path):
    import os
    import signal
    import subprocess
    import sys
    import time

    ready = tmp_path / "ready"
    read_fd, write_fd = os.pipe()
    code = """import os, subprocess, sys, threading, time
from pathlib import Path
from twig.seqlab.align import _stop_on_disconnect
threading.Thread(target=_stop_on_disconnect,args=(int(sys.argv[1]),),daemon=True).start()
child=subprocess.Popen([sys.executable,"-c","import time; time.sleep(60)"])
Path(sys.argv[2]).write_text(str(child.pid))
time.sleep(60)
"""
    with os.fdopen(read_fd, "rb") as reader, os.fdopen(write_fd, "wb") as controller:
        worker = subprocess.Popen(
            [sys.executable, "-c", code, str(read_fd), str(ready)],
            pass_fds=(reader.fileno(),),
            start_new_session=True,
        )
        try:
            deadline = time.monotonic() + 10
            while (
                not ready.is_file()
                and worker.poll() is None
                and time.monotonic() < deadline
            ):
                time.sleep(0.02)
            assert ready.is_file()
            controller.close()
            assert worker.wait(timeout=5) == -signal.SIGKILL
            stat = Path("/proc") / ready.read_text() / "stat"
            deadline = time.monotonic() + 5
            while time.monotonic() < deadline:
                try:
                    if stat.read_text().split(") ", 1)[1][0] == "Z":
                        break
                except (FileNotFoundError, ProcessLookupError):
                    # Linux may reap the child between opening and reading /proc.
                    break
                time.sleep(0.02)
            else:
                pytest.fail("Child is still running after controller disconnect")
        finally:
            if worker.poll() is None:
                os.killpg(worker.pid, signal.SIGKILL)
                worker.wait(timeout=5)
