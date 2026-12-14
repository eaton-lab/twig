"""Exact hit reconstruction and independent MAFFT strategy controls."""

import csv
import io
import random

import pytest

from twig.cli.subcommands import get_parser_align_cds
from twig.seqlab.align_settings import _argv, _grid, _resolve
from twig.seqlab.align_calibrate import _setting_use, _write_usage
from twig.seqlab.fragment_review import _trace
from twig.seqlab.homolog_blocks import _hit_reader
from twig.utils import TwigError


def test_read_discontinuous_query_runs_and_duplicate_subjects():
    a = b"0_0\t0\t80\t1\t1\t6M\t6\t6\t6\t6\n"
    b = b"1_1\t1\t40\t1\t1\t6M\t6\t6\t6\t2ACAT2\n"
    data = io.BytesIO(a + b + a.replace(b"80", b"35"))
    lookup = _hit_reader(data, [[("A", "a"), ("B", "b")], [("C", "c")]], None, 6, {}, 3)
    assert lookup(2) == ({}, [])
    first, traces = lookup(0)
    assert list(first) == ["A", "B"]
    assert [s for s, _ in first["A"][0, "a"]] == [80, 35]
    assert len(traces) == 4
    assert lookup(1)[1][0][-1].counts(1, 19) == (6, 4)
    assert lookup(0) == (first, traces)
    with pytest.raises(TwigError, match="query"):
        _hit_reader(io.BytesIO(b), None, "ref", 6, {}, 1)


def test_btop_runs_match_residuewise_decoding():
    r = random.Random(43)
    for _ in range(200):
        q, s = r.randrange(6), r.randrange(6)
        qs, ss = q + 1, s + 1
        paired = identical = 0
        tokens = []
        for _ in range(40):
            # Separate identity runs with edits so adjacent digits never coalesce.
            count = r.randrange(1, 8)
            tokens.append(str(count))
            paired |= ((1 << count) - 1) << q
            identical |= ((1 << count) - 1) << q
            q += count
            s += count
            for _ in range(r.randint(1, 10)):
                edit = r.choice(["AB", "ET", "SL", "*W", "-C", "D-", "-_"])
                tokens.append(edit)
                if "-" not in edit:
                    paired |= 1 << q
                q += edit[0] != "-"
                s += edit[1] != "-"
        trace = _trace(0, qs, q, ss, s, s + 2, "".join(tokens), [])
        assert (trace.paired, trace.identical) == (paired, identical)


def test_strategy_comparison_includes_auto_without_changing_profile(tmp_path):
    profiles = _grid(["align-cds.backbone-strategy=auto,fast"])
    trials = []
    for name in profiles:
        root = tmp_path / "OG1" / name
        root.mkdir(parents=True)
        (root / "aligned.nt.fa.engine.json").write_text(
            '{"seconds":{"backbone":1.0},"fallback":null}'
        )
        trials.append(
            dict(
                orthogroup="OG1",
                setting=name,
                stages={"align-cds": {"status": "completed"}},
            )
        )
    _write_usage(tmp_path, trials, profiles)
    with (tmp_path / "setting-usage.tsv").open() as stream:
        rows = [
            (r["profile"], r["value"], r["exercised"])
            for r in csv.DictReader(stream, delimiter="\t")
            if r["setting"] == "align-cds.backbone-strategy"
        ]
    assert rows == [("profile-01", "auto", "1"), ("profile-02", "fast", "1")]
    assert "backbone-strategy" not in profiles["profile-01"]["align-cds"]


def test_backbone_grid_defaults_and_validation():
    grid = _grid(["align-cds.backbone-strategy=auto,fast"])
    assert grid["profile-01"] == _resolve({}, preset="hybrid")
    assert "backbone-strategy" not in grid["profile-01"]["align-cds"]
    profile = grid["profile-02"]
    args = get_parser_align_cds().parse_args(
        ["-i", "in.fa", "-o", "out.fa", *_argv(profile["align-cds"])]
    )
    assert args.backbone_strategy == "fast"
    for seconds, expected in [({}, "inactive"), ({"backbone": 0.2}, "exercised")]:
        assert (
            _setting_use(
                "align-cds",
                "backbone-strategy",
                profile,
                {"align-cds": {"status": "completed"}},
                {"seconds": seconds},
            )
            == expected
        )
    with pytest.raises(TwigError, match="backbone-strategy"):
        _resolve({"align-cds": {"backbone-strategy": "fast"}})
    with pytest.raises(TwigError, match="backbone-strategy"):
        _grid(["align-cds.backbone-strategy=unknown"])
