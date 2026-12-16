"""Tests of the opt-in boundary audit. No truth data enter Twig."""

import json

import pytest

from twig.cli.main import main
from twig.seqlab import align_refine as ar
from twig.seqlab.indel_realign import _project
from twig.utils import TwigError


def _rows(*blocks):
    return {f"T{i}__x": "GCC" * 8 + s + "AGT" * 8 for i, s in enumerate(blocks * 4)}


def _audit(rows):
    return ar._audit(rows, {n: n for n in rows})


def test_shift():
    rows = _rows("TTT---GAA", "---TTTGAA", "------GAA")
    audit = _audit(rows)
    assert audit["status"] == "realigned"
    new = {n: _project(s, n, audit, 3) for n, s in rows.items()}
    assert new["T0__x"] == new["T1__x"]
    assert new["T0__x"] == "GCC" * 8 + "TTTGAA" + "AGT" * 8
    assert new["T2__x"] == "GCC" * 8 + "---GAA" + "AGT" * 8
    assert _audit(dict(reversed(rows.items()))) == audit


def test_protect_shared_and_split_collision():
    shared = _rows("AAA" * 5, "AAA" * 5, "---" * 5)
    assert _audit(shared)["status"] == "unchanged"
    rows = _rows("AAA" * 5, "TTT" * 5, "---" * 5)
    audit = _audit(rows)
    assert audit["output_columns"] == 26
    (item,) = audit["intervals"]
    assert (item["start"], item["end"], item["output_end"]) == (9, 13, 18)
    a, b = (item["source_columns"][n] for n in ["T0__x", "T1__x"])
    assert all((x is None) != (y is None) for x, y in zip(a, b, strict=True))
    assert ar._audit(rows, dict.fromkeys(rows, "one"))["status"] == "unassessed"


@pytest.mark.parametrize("uncalled", ["TGA", "NNN", "A!!", "G--"])
def test_disruptions_held(uncalled):
    rows = _rows("AAA" * 5, "TTT" * 5, "---" * 5)
    rows["T0__x"] = "GCC" * 8 + "AAA" * 4 + uncalled + "AGT" * 8
    audit = _audit(rows)
    assert audit["status"] == "unchanged"
    assert audit["intervals"][0]["reason"] == "disrupted"


def test_limits_and_input():
    for data in ({}, {"n": "AA"}, {"n": "AAA", "b": "CCC---"}):
        with pytest.raises(TwigError):
            _audit(data)
    assert _audit(_rows(*["AAA"] * 9))["reason"] == "size_limit"
    assert (
        _audit(_rows("AAA" * 49, "---" * 49))["intervals"][0]["reason"] == "wide_window"
    )


def test_budget_no_partial(monkeypatch):
    rows = _rows(
        "AAA" * 5 + "GCC" * 4 + "AAA" * 5,
        "TTT" * 5 + "GCC" * 4 + "TTT" * 5,
        "---" * 5 + "GCC" * 4 + "---" * 5,
    )
    monkeypatch.setattr(ar, "_MAX_WORK", 2400)
    audit = _audit(rows)
    assert audit["reason"] == "work_limit" and not audit["intervals"]
    assert audit["columns"] == audit["output_columns"]


def test_cli(tmp_path):
    src = tmp_path / "nt.fa"
    raw = "".join(
        f">{n} original\n{s.lower()}\n"
        for n, s in _rows("AAA" * 5, "TTT" * 5, "---" * 5).items()
    )
    src.write_text(raw)
    cmd = f"align-refine -i {src} -o {tmp_path}"
    assert main(cmd + "/audit") == 0
    assert not (tmp_path / "audit/refined.nt.fa").exists()
    assert main(cmd + "/run --realign") == 0
    result = tmp_path / "run"
    out = (result / "refined.nt.fa").read_text()
    assert out.replace("-", "") == raw.replace("-", "")
    assert json.loads((result / "audit.json").read_text())["exported"]
    assert main(cmd + "/run --realign") == 1
    assert src.read_text() == raw
