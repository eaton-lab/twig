"""Regression tests for cross-genome flank tracing and conservative classifications."""

import gzip
import hashlib
from argparse import Namespace

import pytest

from twig.hgt import hgt_evidence as hgt
from twig.hgt.neighborhood import Gene, _bracket, _genes, _links, _windows
from twig.utils import TwigError


def gene(id, start, end, strand="+", contig="chr"):
    return Gene(contig, start, end, strand, id, "gene", id)


SOURCE = (gene("L", 1, 9), gene("R", 50, 57, "-"))


def test_bracket_requires_two_concordant_unique_loci():
    left, right = SOURCE
    assert _bracket({left}, {right}, SOURCE, 40) == ("resolved", SOURCE)
    assert _bracket({left}, {right}, SOURCE, 39)[1] is None
    assert (
        _bracket({left}, {right._replace(contig="else")}, SOURCE, 100)[0]
        == "different_contigs"
    )
    assert _bracket({left}, {right._replace(strand="+")}, SOURCE, 100)[1] is None
    assert _bracket({left}, {right._replace(start=6)}, SOURCE, 100)[1] is None
    assert _bracket(set(), {right}, SOURCE, 100)[0] == "missing_one_anchor"
    assert _bracket({None, left}, {right}, SOURCE, 100)[0] == "unlinked_anchor_hit"
    assert (
        _bracket(
            {left, left._replace(id="other", start=12, end=18)}, {right}, SOURCE, 100
        )[0]
        == "competing_intervals"
    )
    # Both strands change in a whole-block inversion.
    inv = (gene("L", 60, 66, "-"), gene("R", 40, 44, "+"))
    assert _bracket({inv[0]}, {inv[1]}, SOURCE, 40) == ("resolved", inv)


def test_ambiguous_gene_links_and_same_contig_ids(tmp_path):
    gff = tmp_path / "genes.gff"
    gff.write_text(
        "a\tx\tgene\t1\t9\t.\t+\t.\tID=A\n"
        "a\tx\tgene\t18\t29\t.\t+\t.\tID=A\n"
        "b\tx\tpseudogene\t10\t40\t.\t-\t.\tID=A\n"
    )
    parents = tmp_path / "map.tsv"
    parents.write_text(
        "protein_id\tcontig\tsource_gene_id\nP\ta\tA\nQ\tb\tA\nT\tb\tA\nT\ta\tA\n"
    )
    links = _links(parents, _genes(gff), {"P", "Q", "T"})
    assert set(links) == {"Q"}
    assert links["Q"].contig == "b"
    assert links["Q"].kind == "pseudogene"


def test_fasta_interval_boundaries_and_short_contig(tmp_path):
    genome = tmp_path / "genome.fa.gz"
    with gzip.open(genome, "wt") as f:
        f.write(">skip\nAAAAAAAAA\n>chr\naCgtN\nGaCct\n>other\nAAT\n")
    assert _windows(
        genome,
        {
            "x": ("chr", 4, 7),
            "y": ("chr", 1, 4),
            "z": ("other", 2, 3),
            "empty": ("chr", 3, 2),
        },
    ) == {"x": "TNGA", "y": "ACGT", "z": "AT", "empty": ""}
    with pytest.raises(TwigError, match="missing or truncated"):
        _windows(genome, {"x": ("chr", 3, 11)})
    with pytest.raises(TwigError, match="missing or truncated"):
        _windows(genome, {"x": ("absent", 1, 3)})


@pytest.mark.parametrize(
    "seq,status",
    [
        ("ATGNNN", "no_hit_in_assembled_bases_incomplete_interval"),
        ("ATG", "no_detectable_interval_hit"),
    ],
)
def test_negative_requires_a_successful_dna_search(tmp_path, monkeypatch, seq, status):
    def fake_run(cmd, wd, stdout):
        stdout.write_text("##gff-version 3\n")

    monkeypatch.setattr(hgt, "_run", fake_run)
    row = dict(neighborhood="test", assembly="B", contig="chr", start1=100)
    hgt._assess_dna(
        Namespace(miniprot="miniprot", threads=1, min_coverage=65, min_identity=40),
        tmp_path,
        row,
        seq,
        "q",
        "M",
        set(),
    )
    assert row["focal_evidence"] == status
    assert row["window_sha256"] == hashlib.sha256(seq.encode()).hexdigest()

    def truncated(cmd, wd, stdout):
        stdout.write_text("")

    monkeypatch.setattr(hgt, "_run", truncated)
    with pytest.raises(TwigError, match="Missing miniprot GFF header"):
        hgt._assess_dna(
            Namespace(miniprot="miniprot", threads=1, min_coverage=65, min_identity=40),
            tmp_path,
            row,
            seq,
            "q",
            "M",
            set(),
        )


def test_near_best_collapses_isoforms_and_retains_unknown_competitor():
    hits = [
        dict(protein=id, bitscore=bs)
        for id, bs in [("A.1", 100), ("A.2", 97), ("B", 89), ("C", 90)]
    ]
    links = {"A.1": SOURCE[0], "A.2": SOURCE[0], "B": SOURCE[1]}
    assert hgt._near(hits, links, 0.9) == {SOURCE[0], None}


@pytest.mark.parametrize(
    "mapped,expected",
    [
        ([gene("ortholog", 103, 118, "-")], "annotated_and_genomic_hit"),
        (
            [gene("competitor", 103, 118, "+")],
            "annotated_hit_without_concordant_genomic_hit",
        ),
        ([], "genomic_hit_without_matching_annotation"),
    ],
)
def test_reverse_genomic_hit_and_original_coordinates(
    tmp_path, monkeypatch, mapped, expected
):
    def fake_run(cmd, wd, stdout):
        stdout.write_text(
            "##gff-version 3\n"
            "##PAF\tq\t5\t0\t5\t-\tinterval\t30\t4\t19\t15\t15\t60\tfs:i:1\tst:i:0\n"
            "interval\tminiprot\tmRNA\t5\t19\t20\t-\t.\tID=MP01;Identity=0.9;Target=q 1 5\n"
            "interval\tminiprot\tCDS\t5\t19\t.\t-\t0\tParent=MP01\n"
        )

    monkeypatch.setattr(hgt, "_run", fake_run)
    row = dict(neighborhood="candidate", assembly="B", contig="chr", start1=100)
    models = hgt._assess_dna(
        Namespace(miniprot="miniprot", threads=1, min_coverage=65, min_identity=40),
        tmp_path,
        row,
        "ATG" * 10,
        "q",
        "MKKAA",
        mapped,
    )
    assert row["focal_evidence"] == expected
    assert (models[0]["start1"], models[0]["end1"], models[0]["frameshifts"]) == (
        104,
        118,
        1,
    )


def test_source_must_bracket_focal_gene(tmp_path):
    args = Namespace(
        anchors=tmp_path / "anchor.tsv", parent_maps=tmp_path, walk_genes=0
    )
    args.anchors.write_text(
        "neighborhood\tassembly\tleft\tfocal\tright\nsource\tA\tleft\tfocal\tright\n"
    )
    pep = tmp_path / "pep.fa"
    pep.write_text(">left\nMMM\n>right\nFFF\n>focal\nVVV\n")
    gff = tmp_path / "genes.gff"
    gff.write_text(
        "c\tx\tgene\t1\t9\t.\t+\t.\tID=l\n"
        "c\tx\tgene\t33\t41\t.\t-\t.\tID=r\n"
        "c\tx\tgene\t51\t59\t.\t+\t.\tID=f\n"
    )
    (tmp_path / "A.tsv").write_text(
        "protein_id\tsource_protein_id\tcontig\tsource_gene_id\n"
        "A__left\tleft\tc\tl\nA__right\tright\tc\tr\nA__focal\tfocal\tc\tf\n"
    )
    with pytest.raises(TwigError, match="bracket the source locus"):
        hgt._specs(
            args, {"A": (dict(pep=pep, gff=gff, genome=tmp_path / "genome"), {})}
        )


def test_transcriptome_unassessed_without_running_backends(tmp_path):
    args = Namespace(parent_maps=tmp_path)
    rows, genes, hits = hgt._target(
        args,
        tmp_path / "rna",
        "rna",
        ({}, {"source_kind": "transcriptome"}),
        [{"neighborhood": "case"}],
        {},
        {},
        {},
    )
    assert rows[0]["anchor_status"] == "genomic_inputs_unavailable"
    assert rows[0]["focal_evidence"] == "unassessed"
    assert genes == hits == []


def test_augustus_bare_gene_id_links_to_reviewed_parent(tmp_path):
    gff = tmp_path / "braker.gtf"
    gff.write_text(
        "Chr1\tAUGUSTUS\tgene\t200\t400\t.\t+\t.\tg4290\n"
        'Chr1\tAUGUSTUS\tCDS\t200\t400\t.\t+\t0\ttranscript_id "g4290.t1"; gene_id "g4290";\n'
    )
    parents = tmp_path / "map.tsv"
    parents.write_text(
        "protein_id\tcontig\tsource_gene_id\nTax__g4290.t1\tChr1\tg4290\n"
    )
    assert _links(parents, _genes(gff), {"Tax__g4290.t1"})["Tax__g4290.t1"].start == 200


def test_outward_walk_uses_source_order_and_preserves_unavailable_anchors(tmp_path):
    from twig.hgt.neighborhood import _walk_pairs

    annotation = {
        "chr": [
            gene(name, i * 20 + 1, i * 20 + 9)
            for i, name in enumerate(["A", "B", "C", "D", "E"])
        ]
    }
    spec = dict(neighborhood="trial", assembly="S", left="pB", focal="pC", right="pD")
    seqs = {f"p{c}": "MK" for c in "BCDE"}
    seqs["pE2"] = "MKV"
    path = tmp_path / "maps.tsv"
    path.write_text(
        "protein_id\tsource_gene_id\tcontig\n"
        + "".join(f"p{c}\t{c}\tchr\n" for c in "BCDE")
        + "pE2\tE\tchr\n"
    )
    extra, trace = _walk_pairs(
        [spec], annotation, path, {"pC": annotation["chr"][2]}, seqs, 3
    )
    assert [(r["left"], r["right"]) for r in extra] == [("pB", "pE2")]
    assert {r["offset"]: r["status"] for r in trace} == {
        -3: "contig_edge",
        -2: "no_mapped_protein",
        -1: "available",
        1: "available",
        2: "available",
        3: "contig_edge",
    }


def test_gzip_assembly_with_plain_fasta_filename(tmp_path):
    genome = tmp_path / "release.fa"
    genome.write_bytes(gzip.compress(b">chr\nACAtgT\n"))
    assert _windows(genome, {"locus": ("chr", 2, 5)}) == {"locus": "CATG"}
