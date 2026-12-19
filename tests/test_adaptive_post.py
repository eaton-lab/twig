"""Ensure that per-family post filtering cannot bypass coverage or failed tools."""

import json
from pathlib import Path

import pytest
from twig.cli.subcommands import get_parser_align
from twig.seqlab import adaptive_post as post
from twig.seqlab.align_calibrate import _recommend
from twig.seqlab.align_settings import _grid
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def test_opt_in():
    parser = get_parser_align()
    assert not parser.parse_args(["-i", "test", "-o", "out"]).adaptive_post
    assert parser.parse_args(
        ["-i", "test", "-o", "out", "--adaptive-post"]
    ).adaptive_post


def test_ambiguous_codons_and_phased_samples():
    rows = {"A__x": "ATGNNN", "B__x": "ATGA!!", "C__x": "GTC---", "D__x": "GTCGTA"}
    result = post._measure(rows, set("ABCDE"), {"assembly_map": {"B": "A"}})
    assert result == dict(
        copies=4,
        samples=3,
        nt_columns=6,
        callable_nt=16,
        informative_nt_sites=2,
        shared_codons=1,
        assembly_codon_occupancy=0.5,
    )


def _candidate(shared, occupancy, coverage="eligible"):
    return dict(
        status="completed",
        coverage=coverage,
        score=None,
        stages=dict(
            final_export=dict(shared_codons=shared, assembly_codon_occupancy=occupancy)
        ),
    )


@pytest.mark.parametrize(
    "a,b",
    [
        ((5, 0.7), (5, 0.7)),
        ((2, 1.0), (20, 0.8)),
        ((8, 0.9), (9, 0.1)),
        ((0, 0.8), (0, 0.1)),
    ],
)
def test_agreement_with_calibration(a, b):
    profiles = _grid(["align-post.skip-trimal=false,true"])
    trials = {"configured": _candidate(*a), "skip-trimal": _candidate(*b)}
    rows = [
        dict(
            setting=name,
            coverage="eligible",
            orthogroup="OG1",
            stage_status="completed",
            **trial["stages"]["final_export"],
        )
        for name, trial in zip(profiles, trials.values(), strict=True)
    ]
    result = _recommend(rows, profiles, 0.5, preset="hybrid")
    chosen = post._choose(trials)
    assert list(profiles)[list(trials).index(chosen)] == result["ranking"][0]["setting"]
    if a == b:
        assert chosen == "configured"


def test_below_coverage_cannot_win():
    options = {
        "configured": _candidate(9, 0.1),
        "skip-trimal": _candidate(100, 1.0, "below_min_samples"),
    }
    assert post._choose(options) == "configured"
    assert options["skip-trimal"]["score"] is None
    options["configured"].update(status="rejected", coverage="unassessed")
    assert post._choose(options) == "skip-trimal"
    options["skip-trimal"].update(status="rejected", coverage="unassessed")
    assert post._choose(options) == "configured"


def _fake_stage(operation, parser, options, expected, prefix):
    skip = "--skip-trimal" in options
    prefix.parent.mkdir(parents=True)
    folder = prefix.with_suffix(".provenance") / "run"
    folder.mkdir(parents=True)
    full = ">A__1\nACTAAA\n>B__1\nACTAAA\n"
    trimmed = full.replace("AAA", "")
    expected.write_text(full if skip else trimmed)
    prefix.with_suffix(".aa.fa").write_text("TK" if skip else "T")
    prefix.with_suffix(".coverage.json").write_text(
        json.dumps(dict(coverage_status="below_min_samples" if skip else "eligible"))
    )
    artifacts = []
    for role in ["input", "edge_trim", "final_export"]:
        path = folder / role
        path.write_text(expected.read_text() if role == "final_export" else full)
        artifacts.append(dict(role=role, path=role, sha256=digest_file(path)))
    manifest = folder / "manifest.json"
    manifest.write_text(json.dumps(dict(artifacts=artifacts)))
    return dict(status="completed", seconds=1.0, manifest=str(manifest), error=None)


def _trial(tmp_path, policy):
    cds = tmp_path / "cds.fa"
    cds.write_text(">A__1\nACTAAA\n>B__1\nACTAAA\n")
    prefix = tmp_path / "filtered"
    return post._adaptive_post(
        lambda: None, None, ["-i", cds, "-o", prefix], prefix, cds, policy
    )


@pytest.mark.parametrize("mapped", [True, False])
def test_selected_exports_and_receipts(tmp_path, monkeypatch, mapped):
    monkeypatch.setattr(post, "_run_stage", _fake_stage)
    receipt = _trial(tmp_path, dict(min_samples_map=mapped, min_samples=2))
    name = "configured" if mapped else "skip-trimal"
    assert receipt["selected"] == name
    for ext in ["nt.fa", "aa.fa", "coverage.json", "provenance/run/manifest.json"]:
        file = "filtered." + ext
        assert (tmp_path / file).read_bytes() == (
            tmp_path / "filtered.candidates" / name / file
        ).read_bytes()
    report = json.loads((tmp_path / "filtered.adaptive.json").read_text())
    cfg = report["candidates"]["configured"]
    assert cfg["stages"]["final_export"]["lost"]["callable_nt"] == 6
    assert cfg["half_or_more_lost_after_edges"]
    evidence = Path(cfg["manifest"]).parent / "input"
    evidence.write_text("tampered")
    with pytest.raises(TwigError, match="Changed post-filter"):
        post._describe(
            {"manifest": cfg["manifest"], "status": "completed"},
            tmp_path / "filtered",
            {"A", "B"},
            {"min_samples": 2},
        )


def test_no_publication_after_backend_failure(tmp_path, monkeypatch):
    def run(operation, parser, options, expected, prefix):
        if "--skip-trimal" in options:
            return dict(status="failed", error="Java error", manifest=None, seconds=0.0)
        return _fake_stage(operation, parser, options, expected, prefix)

    monkeypatch.setattr(post, "_run_stage", run)
    assert _trial(tmp_path, {"min_samples": 2})["status"] == "failed"
    assert not (tmp_path / "filtered.nt.fa").exists()


def test_stress_scores_use_original_columns_after_deletion():
    from benchmarks.transfer.post_stress import _pairs

    rows = {"a": "AAA---TTTGGG", "b": "TTCGCTTTCCCA", "c": "TTAGGCATTGGG"}
    filtered = {n: s[6:] for n, s in rows.items()}
    assert _pairs(filtered, {3}, rows) == (3, 3, 0)
    assert _pairs(filtered, {1}, rows) == (6, 0, 0)


def test_report_uses_selected_retry_and_checks_digest(tmp_path, monkeypatch):
    from twig.seqlab.post_report import _post_report

    monkeypatch.setattr(post, "_run_stage", _fake_stage)
    retry = tmp_path / "attempts/new/twig-post/OG1"
    retry.mkdir(parents=True)
    _trial(retry, {"min_samples": 2})
    saved = retry / "filtered.adaptive.json"
    public = tmp_path / "twig-post/OG1"
    public.mkdir(parents=True)
    (public / "filtered.adaptive.json").write_text("discarded retry")
    files = {str(saved.relative_to(tmp_path)): digest_file(saved)}
    (public / "family.json").write_text(json.dumps({"files": files}))
    for run in ["ok", "stale"]:
        scratch = tmp_path / run
        scratch.mkdir()
        (scratch / "families.tsv").write_text("orthogroup\nOG1\n")
        if run == "ok":
            _post_report(tmp_path, scratch)
            rows = (scratch / "post-filter.tsv").read_text().splitlines()
            assert len(rows) == 7
            assert rows[-1].startswith("OG1\tskip-trimal\t1\tcompleted\teligible")
        else:
            saved.write_text("{}")
            with pytest.raises(TwigError, match="stale"):
                _post_report(tmp_path, scratch)


@pytest.mark.parametrize(
    ("state", "expected"),
    [
        ("eligible", "local"),
        ("below_min_samples", "configured"),
        ("rejected", "configured"),
        ("failed", None),
    ],
)
def test_local_candidate_must_pass_final_coverage(
    tmp_path, monkeypatch, state, expected
):
    from twig.seqlab import local_homology

    def compare(root, policy, trials, winner):
        assert winner == "skip-trimal"
        return "configured", dict(
            status="veto",
            initial="skip-trimal",
            blocks=[dict(start=2, end=2, status="weak")],
        )

    def run(operation, parser, options, output, prefix):
        if prefix.parent.name == "local":
            assert operation.keywords["local_mask"]["intervals"] == [[2, 2]]
            if state == "rejected":
                manifest = tmp_path / "rejected.json"
                manifest.write_text(json.dumps({"artifacts": []}))
                return dict(
                    status=state, error=state, manifest=str(manifest), seconds=0.0
                )
            if state == "failed":
                return dict(status=state, error=state, manifest=None, seconds=0.0)
        return _fake_stage(operation, parser, options, output, prefix)

    original = post._describe

    def describe(receipt, prefix, samples, policy):
        result = original(receipt, prefix, samples, policy)
        if prefix.parent.name == "local" and state == "below_min_samples":
            result["coverage"] = state
        return result

    monkeypatch.setattr(post, "_run_stage", run)
    monkeypatch.setattr(post, "_describe", describe)
    monkeypatch.setattr(local_homology, "_check_blocks", compare)
    result = _trial(tmp_path, dict(min_samples=2, check_recovered_blocks=True))
    assert result["selected"] == expected
    assert (tmp_path / "filtered.nt.fa").exists() == (expected is not None)
    assert (result["status"] == "failed") == (state == "failed")
