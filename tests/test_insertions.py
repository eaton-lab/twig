"""Check guarded comparisons and conservative local insertion alignment."""

import shutil

import pytest

from twig.cli.subcommands import get_parser_align_calibrate
from twig.seqlab.align_calibrate import _load_settings, _recommend
from twig.seqlab.local_frame import _merge_paths
from twig.utils import TwigError


def test_paired_grid():
    parser = get_parser_align_calibrate()

    def parse(*axes):
        return _load_settings(
            parser.parse_args(["-i", "prep", "-o", "out", "--compare-guarded", *axes])
        )[0]

    assert len(parse()) == 24
    profiles = parse("--vary", "align-post.trimal-algorithm=gappyout")
    assert len(profiles) == 2
    assert "enrichment-method" not in profiles["profile-01"]["align-cds"]
    assert profiles["profile-02"]["align-cds"]["enrichment-method"] == "guarded"
    rows = [
        dict(
            setting=k,
            orthogroup="OG1",
            coverage="eligible",
            stage_status="completed",
            shared_codons=30,
            taxon_codon_occupancy=1,
        )
        for k in profiles
    ]
    result = _recommend(rows, profiles, 0.5, preset="hybrid")
    assert (
        result["by_enrichment"]["guarded"]["preferred_profile"]
        == "settings/profile-02.json"
    )
    assert (
        result["by_enrichment"]["macse"]["preferred_profile"]
        == "settings/profile-01.json"
    )
    for bad in (
        ["--preset", "macse"],
        ["--vary", "align-cds.engine=hybrid,macse"],
        ["--vary", "align-cds.enrichment-method=macse"],
    ):
        with pytest.raises(TwigError):
            parse(*bad)


def _insert(s, pos=1):
    return "anchor", [(pos - 1, "GAT")] + [
        (None, s[i : i + 3]) for i in range(0, len(s), 3)
    ] + [(pos, "AGT")]


S = "ATGGCTACTCCTTTTCGTCTGAGCGTGAAAATCTGG"
BASE = {"anchor": "GATAGTAGT"}


@pytest.mark.skipif(not shutil.which("mafft"), reason="MAFFT required")
def test_local_merge(tmp_path):
    second = S[:15] + "AAC" + S[15:]
    paths = {
        "a": _insert(S),
        "b": _insert(second),
        "c": _insert(S),
        "d": _insert(S, 2),
        "e": _insert("A!!" + S),
    }
    report = []
    new = _merge_paths(BASE, paths, local_work=tmp_path, report=report)
    assert new["a"] == new["c"]
    assert len(report) == 1 and report[0]["aligned_nt"] == len(second)
    assert report[0]["copies"] == ["a", "b", "c"]
    assert len(new["a"]) == len(_merge_paths(BASE, paths)["a"]) - len(S)
    assert new["e"].replace("-", "") == "GAT" + "A!!" + S + "AGT"
    assert new["b"].replace("-", "") == "GAT" + second + "AGT"
    assert new["d"].replace("-", "") == "GAT" + S + "AGT"
    assert new == _merge_paths(
        BASE, dict(reversed(list(paths.items()))), local_work=tmp_path
    )


def test_separate_unrelated_and_interrupted(tmp_path):
    paths = {
        k: _insert(s)
        for k, s in enumerate((S, "TGG" * 12, "A!!" + S, S + "TAA", "GTC"))
    }
    assert _merge_paths(BASE, paths, local_work=tmp_path) == _merge_paths(BASE, paths)


def test_projection_keeps_synonymous_codons(tmp_path):
    b = S.replace("GCT", "GCC")
    new = _merge_paths(BASE, {"a": _insert(S), "b": _insert(b)}, local_work=tmp_path)
    assert len(new["a"]) == len(S) + 9
    assert new["b"] == "GAT" + b + "AGT---"
