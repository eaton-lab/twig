import csv

import pytest
from twig.seqlab.align_resolve import _guide, _preview
from twig.utils import TwigError


def test_guide_deterministic():
    proteins = dict(a="AAALSLSP", b="AAALSLST", c="ARENAHWM", d="ARENAHWT")
    tree, tips, groups = _guide(proteins, 5, 2)
    assert _guide(dict(reversed(list(proteins.items()))), 5, 2) == (tree, tips, groups)
    assert groups["a"][0] == groups["b"][0] != groups["c"][0]
    with pytest.raises(TwigError, match="distinct"):
        _guide(dict.fromkeys(proteins, "AAALSLSP"), 4, 2)


def test_block_projection(tmp_path, monkeypatch):
    src = tmp_path / "cds.fa"
    src.write_text(
        ">a\nGCTGCTGCTTTGTCGTTGTCGCCT\n>b\nGCTGCTGCTTTGTCGTTGTCGACT\n>c\nGCTCGTGA AAATGCTCATTGGATG\n>d\nGCTCGTGAAAATGCTCATTGGACT\n>e\nGCNGCT\n".replace(
            " ", ""
        )
    )
    monkeypatch.setattr(
        "twig.seqlab.align_resolve._protein_msa", lambda proteins, work: proteins
    )
    out = tmp_path / "blocks"
    d = _preview(
        src,
        out,
        target=2,
        landmarks=4,
        align=True,
        limits={"copies": 4, "additions": 1},
    )
    assert d["placed"] == d["aligned"] == 4 and d["copies"] == 5
    assert d["reasons"] == ["copies"]
    assert len(list(csv.DictReader((out / "members.tsv").open(), delimiter="\t"))) == 5
    assert all(b["gap_fraction"] == 0 for b in d["blocks"])
    with pytest.raises(TwigError, match="new preview"):
        _preview(src, out, target=2, landmarks=4, align=True)


def test_no_backbone_keeps_every_copy_without_predicting_enrichment(tmp_path):
    src = tmp_path / "ambiguous.fa"
    src.write_text("".join(f">{name}__id\n{'N'*60}\n" for name in "ABCD"))
    out = tmp_path / "out"
    result = _preview(
        src, out, target=2, landmarks=4, align=True, limits={"additions": 2}
    )
    assert result["uncertain"] == 4
    assert result["additions"] == 0 and not result["reasons"]
    assert result["unresolved"] and result["placed"] == 0
    assert not (out / "guide.nwk").exists()
    assert len((out / "members.tsv").read_text().splitlines()) == 5
