"""Choice, reporting and cleanup of the temporary-file directory."""

import os
import signal
import tempfile

import pytest

from twig.utils import TwigError, scratch
from twig.utils.slurm_plan import _sbatch_headers, _scratch_export, _slurm_resources


def _dirs(tmp_path, *names):
    paths = []
    for name in names:
        path = tmp_path / name
        path.mkdir()
        paths.append(path)
    return paths


def _types(monkeypatch, shared):
    monkeypatch.setattr(
        scratch,
        "filesystem_type",
        lambda path: "nfs4" if any(str(path) == str(s) for s in shared) else "xfs",
    )


def test_order_flag_then_env_then_slurm_then_tmpdir(tmp_path, monkeypatch):
    flag, twig, slurm, tmp = _dirs(tmp_path, "flag", "twig", "slurm", "tmp")
    _types(monkeypatch, [])
    env = {"TWIG_TMPDIR": str(twig), "SLURM_TMPDIR": str(slurm), "TMPDIR": str(tmp)}
    assert scratch.resolve_scratch(flag, environ=env).source == "--tmpdir"
    chosen = scratch.resolve_scratch(None, environ=env)
    assert (chosen.base, chosen.source) == (twig, "TWIG_TMPDIR")
    del env["TWIG_TMPDIR"]
    assert scratch.resolve_scratch(None, environ=env).base == slurm
    del env["SLURM_TMPDIR"]
    assert scratch.resolve_scratch(None, environ=env).base == tmp


def test_automatic_candidates_skip_shared_storage(tmp_path, monkeypatch):
    slurm, tmp = _dirs(tmp_path, "slurm", "tmp")
    _types(monkeypatch, [slurm])
    env = {"SLURM_TMPDIR": str(slurm), "TMPDIR": str(tmp)}
    chosen = scratch.resolve_scratch(None, environ=env)
    assert chosen.base == tmp and not chosen.shared
    # When nothing is local, the first usable directory is used with a warning.
    _types(monkeypatch, [slurm, tmp, "/tmp"])
    chosen = scratch.resolve_scratch(None, environ=env)
    assert chosen.base == slurm and chosen.shared
    assert any("No node-local" in w for w in chosen.warnings)


def test_explicit_shared_is_used_with_warning(tmp_path, monkeypatch):
    (shared,) = _dirs(tmp_path, "shared")
    _types(monkeypatch, [shared])
    chosen = scratch.resolve_scratch(shared, environ={})
    assert chosen.base == shared and chosen.shared
    assert any("shared nfs4" in w for w in chosen.warnings)


def test_explicit_missing_or_unwritable_is_an_error(tmp_path):
    with pytest.raises(TwigError, match="--tmpdir is not a writable"):
        scratch.resolve_scratch(tmp_path / "missing", environ={})
    with pytest.raises(TwigError, match="TWIG_TMPDIR is not a writable"):
        scratch.resolve_scratch(None, environ={"TWIG_TMPDIR": str(tmp_path / "x")})


def test_low_space_warning(tmp_path, monkeypatch):
    _types(monkeypatch, [])
    monkeypatch.setattr(scratch, "LOW_SPACE", 2**62)
    chosen = scratch.resolve_scratch(tmp_path, environ={})
    assert any("GB free" in w for w in chosen.warnings)


def test_run_directory_is_removed_after_success_and_failure(tmp_path, monkeypatch):
    _types(monkeypatch, [])
    with scratch.scratch_dir(tmp_path, command="t") as chosen:
        run = chosen.run
        assert run.parent == tmp_path and run.name.startswith("twig-t-")
        (run / "big").write_text("x")
        assert scratch.current_scratch()["run"] == str(run)
    assert not run.exists() and scratch.current_scratch() is None
    with pytest.raises(RuntimeError):
        with scratch.scratch_dir(tmp_path, command="t") as chosen:
            run = chosen.run
            raise RuntimeError
    assert not run.exists()


def test_sigterm_unwinds_and_cleans(tmp_path, monkeypatch):
    _types(monkeypatch, [])
    with pytest.raises(SystemExit) as caught:
        with scratch.scratch_dir(tmp_path, command="t") as chosen:
            run = chosen.run
            os.kill(os.getpid(), signal.SIGTERM)
    assert caught.value.code == 128 + signal.SIGTERM
    assert not run.exists()
    assert signal.getsignal(signal.SIGTERM) is not None


def test_process_scratch_sets_and_restores_environment(tmp_path, monkeypatch):
    _types(monkeypatch, [])
    monkeypatch.setenv("TMPDIR", "/original")
    before = tempfile.tempdir
    with scratch.process_scratch(tmp_path, command="t") as chosen:
        assert os.environ["TMPDIR"] == str(chosen.run)
        assert tempfile.gettempdir() == str(chosen.run)
        assert scratch.diamond_tmpdir() == ["--tmpdir", str(chosen.run)]
        assert f"-Djava.io.tmpdir={chosen.run}" in os.environ["JAVA_TOOL_OPTIONS"]
    assert os.environ["TMPDIR"] == "/original"
    assert tempfile.tempdir == before


def test_filesystem_type_reads_mountinfo(monkeypatch):
    monkeypatch.setattr(
        scratch,
        "_mounts",
        lambda: [("/moto/eaton", "nfs4"), ("/moto", "nfs4"), ("/", "xfs")],
    )
    assert scratch.filesystem_type("/moto/eaton/users/x") == "nfs4"
    assert scratch.filesystem_type("/tmp") == "xfs"


def test_slurm_tmpdir_option_becomes_an_export(tmp_path):
    options = _slurm_resources(
        ["account=eaton", "tmpdir=/local/slurm-job-%j"], "align", 4
    )
    assert "#SBATCH --account=eaton" in _sbatch_headers(options)
    assert not any("tmpdir" in line for line in _sbatch_headers(options))
    assert _scratch_export(options) == [
        'export TWIG_TMPDIR="/local/slurm-job-${SLURM_JOB_ID}"'
    ]
    with pytest.raises(TwigError, match="absolute"):
        _scratch_export({"tmpdir": "relative/dir"})
    with pytest.raises(TwigError, match="only %j and %u"):
        _scratch_export({"tmpdir": "/x/%a"})


def test_diamond_pw_passes_run_scratch(tmp_path, monkeypatch):
    from argparse import Namespace

    from twig.seqlab import diamond_pw

    seen = []
    monkeypatch.setattr(
        diamond_pw.subprocess, "run", lambda cmd, **kw: seen.append(cmd)
    )
    args = Namespace(
        threads=1,
        max_target_seqs=None,
        evalue=1e-3,
        min_bitscore=None,
        scratch=tmp_path,
    )
    diamond_pw._blast_pair("diamond", "q.fa", "db", tmp_path / "o.gz", args)
    cmd = seen[0]
    assert cmd[cmd.index("--tmpdir") + 1] == str(tmp_path)
