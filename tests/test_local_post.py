"""Regression checks for the opt-in edge-based local filter."""

import pytest
from twig.cli.subcommands import get_parser_align_post
from twig.seqlab.align_settings import _resolve, _argv
from twig.seqlab.local_post import _screen, _flank_pairs
from twig.seqlab.local_homology import _masked_rows
from twig.utils import TwigError

_BASE = "GCAATGAAAGGTCACCAATGCACT" * 5


def _rows():
    # Distinct phases of balanced cyclic permutations yield no excess
    # identity, despite full occupancy at every challenging position.
    unit = ["AAA", "GCA", "TGT", "GGT", "CCT", "CAT", "TTA", "GAA"]
    return {
        f"T{i}__a": _BASE + "".join((unit[i:] + unit[:i]) * 3) + _BASE for i in range(8)
    }


def test_weak_tract_and_lineage():
    rows = _rows()
    result = _screen(rows, {})
    assert result["status"] == "trimmed"
    assert result["intervals"] == [[41, 63]]
    rows["T1__a"] = rows["T0__a"]
    assert not _screen(rows, {})["intervals"]
    assert _screen(rows, {})["blocks"][0]["reason"] == "lineage_signal"


def test_terminal_and_disruption():
    rows = {n: s[120:] for n, s in _rows().items()}
    assert _screen(rows, {})["reason"] == "extensive_divergence"
    rows = {n: s + _BASE for n, s in rows.items()}
    assert _screen(rows, {})["intervals"][0][0] == 1
    rows["T0__a"] = "AA!TAA" + rows["T0__a"][6:]
    info = _screen(rows, {})
    assert info["intervals"] and info["intervals"][0][0] > 2
    masked = _masked_rows(rows, dict(info, sha256="p"), "p")
    assert masked["T0__a"].startswith("AA!TAA")
    assert all(len(s) % 3 == 0 for s in masked.values())


def test_samples_order_and_abstention():
    rows = _rows()
    assert _screen(dict(reversed(rows.items())), {}) == _screen(rows, {})
    assert (
        _screen(rows, {f"T{i}": "same" for i in range(8)})["reason"]
        == "insufficient_samples"
    )
    assert (
        _screen({n: s[120:192] for n, s in rows.items()}, {})["blocks"][0]["reason"]
        == "insufficient_flanks"
    )
    assert _screen({n: _BASE for n in rows}, {})["intervals"] == []
    with pytest.raises(TwigError):
        _screen({"a": "AT"}, {})


def test_paralog_flanks_require_unique_reciprocal_match():
    flank = "ACTG" * 8
    assert not _flank_pairs(
        {"a": flank, "b": flank, "b2": flank}, {"a": "a", "b": "b", "b2": "b"}, 18, 24
    )


def test_opt_in():
    parser = get_parser_align_post()
    assert "local-post" not in _resolve({})["align-post"]
    post = _resolve({"align-post": {"local-post": True}})["align-post"]
    args = parser.parse_args(["-i", "in.fa", "-o", "out", *_argv(post)])
    assert args.local_post and not args.skip_trimal
    with pytest.raises(SystemExit):
        parser.parse_args(["-i", "in.fa", "-o", "out", "--local-post", "--skip-trimal"])
    with pytest.raises(TwigError):
        _resolve({"align-post": {"local-post": True, "skip-trimal": True}})


def test_limits_and_sparse_markers():
    rows = _rows()
    large = {f"T{i}__a": _BASE for i in range(257)}
    assert _screen(large, {})["reason"] == "size_limit"
    # A singleton inside a weak block must survive the column projection.
    changed = {
        n: s[:150] + ("AAA" if n == "T0__a" else "---") + s[150:]
        for n, s in rows.items()
    }
    report = _screen(changed, {})
    assert report["intervals"] == [[41, 50], [52, 64]]
    result = _masked_rows(changed, {**report, "sha256": "a"}, "a")
    assert result["T0__a"][120:123] == "AAA"


def test_profile_usage(tmp_path):
    from twig.seqlab.align_calibrate import _write_usage

    profiles = {
        "old": _resolve({}),
        "new": _resolve({"align-post": {"local-post": True}}),
    }
    items = [
        dict(
            orthogroup="OG1", setting=k, stages={"align-post": {"status": "completed"}}
        )
        for k in profiles
    ]
    _write_usage(tmp_path, items, profiles)
    log = (tmp_path / "setting-usage.tsv").read_text()
    assert "old\talign-post.local-post\tFalse\t1\t0\t0" in log
    assert "new\talign-post.local-post\tTrue\t1\t0\t0" in log
    assert "new\talign-post.trimal-algorithm\tautomated1\t0\t1\t0" in log
    assert "local-post" not in profiles["old"]["align-post"]
