"""Check ordered INSDC gene segments in neighborhood and isoform readers."""

import gzip

import pytest

from twig.hgt.neighborhood import _genes
from twig.locus.reference_index import _offsets
from twig.seqlab.family_context import _layout
from twig.seqlab.isoform_map import _annotation_index
from twig.utils import TwigError


def _gene(gid, lo, hi, *, chrom="chr", strand="+", attrs="is_ordered=true"):
    return f"{chrom}\tDDBJ\tgene\t{lo}\t{hi}\t.\t{strand}\t.\tID={gid};{attrs}\n"


def test_nested_striga_gene_parts(tmp_path):
    # Original SGA v2.0 intervals. Different IDs overlap, and one locus
    # lies entirely inside another. Neither adjacency nor overlap binds IDs.
    parts = {
        "gene-STAS_14066": [
            (666078, 666511),
            (667464, 667616),
            (667707, 667739),
            (667758, 667814),
            (676451, 677702),
        ],
        "gene-STAS_14093": [(667464, 667739), (667758, 667819), (667843, 668071)],
    }
    path = tmp_path / "source.gff3.gz"
    with gzip.open(path, "wt") as fh:
        fh.write("##gff-version 3\n")
        for lo, hi, gid in sorted(
            ((lo, hi, g) for g, v in parts.items() for lo, hi in v), reverse=True
        ):
            fh.write(_gene(gid, lo, hi))
        fh.write(_gene("neighbor", 700000, 700999, attrs="Name=next"))
        fh.write(
            "chr\tDDBJ\tmRNA\t667464\t668071\t.\t+\t.\tID=T;Parent=gene-STAS_14093\n"
        )
        fh.write("chr\tDDBJ\tCDS\t667464\t667739\t.\t+\t0\tParent=T;protein_id=P\n")
    raw = path.read_bytes()
    genes = {g.id: g for g in _genes(path, reference=True)["chr"]}
    assert len(genes) == 3
    for gid, segments in parts.items():
        assert list(genes[gid].parts) == segments
    assert _layout(path)[0]["chr"] == [
        (666078, 677702, "gene-STAS_14066"),
        (667464, 668071, "gene-STAS_14093"),
        (700000, 700999, "neighbor"),
    ]
    models = {k: dict(status="verified", contig="chr", gene=k) for k in genes}
    assert _offsets(
        models, {k: [(g.start - 1, g.end)] for k, g in genes.items()}, path
    ) == {
        "gene-STAS_14066": ["chr", 0],
        "gene-STAS_14093": ["chr", 1],
        "neighbor": ["chr", 2],
    }
    assert _annotation_index(path, {"P"}) == ({"P": {("chr", "gene-STAS_14093")}}, {})
    assert path.read_bytes() == raw


def test_negative_strand_and_escaped_id(tmp_path):
    path = tmp_path / "ref.gff3"
    path.write_text(
        _gene("a%2Cb", 31, 60, strand="-") + _gene("a%2Cb", 10, 15, strand="-")
    )
    (gene,) = _genes(path, reference=True)["chr"]
    assert (gene.id, gene.strand, gene.parts) == ("a,b", "-", ((10, 15), (31, 60)))


@pytest.mark.parametrize(
    "other,reason",
    [
        (_gene("G", 10, 20), "overlapping"),
        (_gene("G", 1, 10), "overlapping"),
        (_gene("G", 11, 20, chrom="chr2"), "conflicting"),
        (_gene("G", 11, 20, strand="-"), "conflicting"),
        (_gene("G", 11, 20, attrs="is_ordered=true;locus_tag=another"), "conflicting"),
        (_gene("G", 11, 20, attrs="is_ordered=false"), "repeated reference"),
        (_gene("G", 20, 19), "invalid gene interval"),
    ],
)
def test_conflicting_annotations(tmp_path, other, reason):
    path = tmp_path / "broken.gff3"
    path.write_text(_gene("G", 1, 10) + other)
    with pytest.raises(TwigError, match=reason):
        _genes(path, reference=True)
    with pytest.raises(TwigError):
        _annotation_index(path, set())


def test_unmarked_repeats_remain_ambiguous(tmp_path):
    path = tmp_path / "dup.gff3"
    path.write_text(
        _gene("G", 1, 10, attrs="Name=one") + _gene("G", 22, 30, attrs="Name=two")
    )
    assert len(_genes(path)["chr"]) == 2
    assert ("chr", "G") in _annotation_index(path, set())[1]
    with pytest.raises(TwigError, match="repeated reference gene 'G'"):
        _genes(path, reference=True)
