"""Checks for missing-member rescue, including a blind synthetic competitor."""

import json
from argparse import Namespace

import pytest

from twig.locus.cli import get_parser_locus_revise
from twig.locus.targeted_rescue import (
    _discover,
    _models,
    _shared,
    _source_frame,
    _targets,
)
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def test_requests_are_explicit_and_paired(tmp_path):
    table = tmp_path / "targets.tsv"
    table.write_text("family\tassembly\nOG1\tA\nOG2\tB\n")
    parser = get_parser_locus_revise()
    args = parser.parse_args(["-i", "a", "--targets", str(table), "-o", "r"])
    assert _targets(args, ["OG1", "OG2"], ["A", "B"]) == [("OG1", "A"), ("OG2", "B")]
    args.groups = ["OG1"]
    with pytest.raises(TwigError, match="Choose"):
        _targets(args, ["OG1", "OG2"], ["A", "B"])
    args.groups = None
    table.write_text("family\tassembly\nOG1\tA\nOG1\tA\n")
    with pytest.raises(TwigError, match="distinct"):
        _targets(args, ["OG1"], ["A"])


def test_rank_by_distinct_samples_keep_competing_loci():
    def hit(contig, start, q):
        return dict(
            location=dict(contig=contig, strand="-"),
            features=[dict(start=start, end=start + 15)],
            query_id=q,
            query_coverage=1,
        )

    hits = [
        hit("chr1", 10, "A__1"),
        hit("chr1", 10, "A__2"),
        hit("chr2", 20, "A__1"),
        hit("chr2", 20, "B__1"),
    ]
    ann = {
        "match": {"features": [dict(contig="chr2", strand="-", start=30, end=40)]},
        "opposite": {"features": [dict(contig="chr2", strand="+", start=20, end=35)]},
    }
    best, other = _models(hits, ann)
    assert (best["query_samples"], best["overlaps"]) == (2, ["match"])
    assert (other["contig"], other["query_samples"]) == ("chr1", 1)


def test_shared_codons_need_two_other_species_and_exact_frame():
    final = {
        "A__1": "AAACCC",
        "A__2": "AAACCC",
        "B__1": "AAACCC",
        "B__2": "AAACCC",
        "C__1": "AAANNN",
    }
    assert _shared(final, "A__1") == 1
    assert _source_frame(final, final, "A__1", "AAACCC") == 1
    assert _source_frame(final, final, "A__1", "GAAACCC") == "unassessed"


@pytest.mark.parametrize("has_hit", [True, False])
def test_discovery_cache_and_annotated_alternative(tmp_path, has_hit):
    # Hide the locus ID from the request. Only the fake aligner's reported
    # coordinates should lead to the annotated and projected exon chains.
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr\n" + "ATG" * 40 + "\n")
    gff = tmp_path / "models.gff"
    gff.write_text(
        "chr\ttest\tmRNA\t1\t93\t.\t+\t.\tID=hidden\n"
        "chr\ttest\tCDS\t1\t93\t.\t+\t0\tParent=hidden\n"
    )
    inputs = {
        k: dict(path=str(p), sha256=digest_file(p))
        for k, p in [("genome", genome), ("gff", gff)]
    }
    output = "##gff-version 3\n"
    if has_hit:
        output += "##PAF\tA__1\t30\t0\t30\t+\tchr\t120\t0\t90\t30\t30\t60\nchr\tm\tmRNA\t1\t90\t.\t+\t.\tID=m;Target=A__1 1 30\nchr\tm\tCDS\t1\t90\t.\t+\t0\tParent=m\n"
    exe = tmp_path / "miniprot"
    exe.write_text(
        "#!/usr/bin/env python3\nimport sys,pathlib\nif '-d' in sys.argv: pathlib.Path(sys.argv[sys.argv.index('-d')+1]).write_text('index')\nelse: print("
        + repr(output)
        + ")\n"
    )
    exe.chmod(0o755)
    args = Namespace(
        threads=1, timeout=10, max_genomic_candidates=2, cache_mode="reuse"
    )
    for run, status in [("first", "miss"), ("second", "hit")]:
        work = tmp_path / run
        work.mkdir()
        (work / "queries.fa").write_text(">A__1\n" + "M" * 30 + "\n")
        chains, models = _discover(
            work, inputs, str(exe), args, tmp_path / "cache", {"A__1": "M" * 30}
        )
        assert json.loads((work / "index.json").read_text())["status"] == status
        assert bool(chains) == has_hit
        assert {m["kind"]: len(m["sequence"]) for m in models} == (
            {"released": 93, "projected": 90} if has_hit else {}
        )


def test_trial_preserves_unsorted_inputs_and_parent_genes(tmp_path):
    from twig.locus.targeted_rescue import _trial_prepared
    from twig.locus.transcript_review import _fasta, _rows

    parents = tmp_path / "parents.tsv"
    parents.write_text(
        "protein_id\tassembly\tcontig\tgene_id\nZ__9\tZ\tz\tg9\nA__1\tA\ta\tg1\n"
    )
    original = {"Z__9": "GGG", "A__1": "AAA"}
    candidate = dict(source="T.1", sequence="CCC", contig="chr2", parent_gene="g2")
    prep = dict(orthogroups={"selection": {"min_samples": 2}}, samples={})
    output, pid = _trial_prepared(
        tmp_path / "arm", tmp_path, prep, "OG1", original, parents, candidate, "T"
    )
    family = output / "orthogroups/OG1"
    assert list(_fasta(family / "input.cds.fa").items()) == [
        *original.items(),
        (pid, "CCC"),
    ]
    assert list(_rows(family / "isoform-parents.tsv")) == [
        *list(_rows(parents)),
        dict(protein_id=pid, assembly="T", contig="chr2", gene_id="g2"),
    ]
    assert len(original) == 2


def test_fusion_counts_unique_same_strand_coding_bases_by_native_gene(tmp_path):
    from twig.locus.annotation import _annotation
    from twig.locus.fusion import _cds_bins, _fusion_check

    path = tmp_path / "native.gff3"

    # Two isoforms share exon A. B overlaps it by ten bases; its intron
    # contains another gene. Neither shared bases nor introns count twice.
    def model(gene, tx, strand, exons):
        return [
            f"c\tt\tmRNA\t1\t1000\t.\t{strand}\t.\tID={tx};Parent={gene}",
            *(f"c\tt\tCDS\t{a}\t{b}\t.\t{strand}\t0\tParent={tx}" for a, b in exons),
        ]

    lines = [
        *model("A", "A1", "+", [(1, 100)]),
        *model("A", "A2", "+", [(1, 100)]),
        *model("B", "B1", "+", [(91, 110), (351, 430)]),
        *model("intronic", "I", "+", [(201, 300)]),
        *model("opposite", "O", "-", [(1, 430)]),
    ]
    path.write_text("\n".join(lines) + "\n")
    ix = _cds_bins(_annotation(path), [])
    mids, check = _fusion_check("c", "+", [(0, 110), (350, 430)], ix)
    assert mids == ["A1", "A2", "B1"]
    assert check["status"] == "possible_fusion"
    assert [(r["gene"], r["unique_bp"]) for r in check["loci"]] == [
        ("A", 90),
        ("B", 90),
    ]
    assert (
        _fusion_check("c", "+", [(0, 110), (350, 429)], ix)[1]["status"] == "no_warning"
    )
    assert _fusion_check("c", "-", [(0, 430)], ix)[1]["status"] == "no_warning"
    assert _fusion_check("other", "+", [(0, 430)], ix)[1]["status"] == "unassessed"


def test_unlinked_cds_veto_and_fragmented_native_annotation(tmp_path):
    from twig.locus.annotation import _annotation
    from twig.locus.fusion import _cds_bins, _fusion_check

    # One continuous real CDS annotated as two genes must still be replayable.
    path = tmp_path / "split.gff"
    path.write_text(
        "c\tt\tmRNA\t1\t120\t.\t+\t.\tID=t1;Parent=g1\n"
        "c\tt\tCDS\t1\t120\t.\t+\t0\tParent=t1\n"
        "c\tt\tmRNA\t121\t240\t.\t+\t.\tID=t2;Parent=g2\n"
        "c\tt\tCDS\t121\t240\t.\t+\t0\tParent=t2\n"
    )
    hit = dict(
        location=dict(contig="c", strand="+"),
        features=[dict(start=0, end=240)],
        query_id="A__q",
        query_coverage=1.0,
    )
    (row,) = _models([hit], _annotation(path))
    assert row["native_fusion"]["status"] == "possible_fusion"
    assert row["exons"] == ((0, 240),) and row["overlaps"] == ["t1", "t2"]
    with path.open("a") as f:
        f.write("c\tt\tCDS\t1\t120\t.\t+\t0\tID=unlinked\n")
    unlinked = []
    models = _annotation(path, unlinked_cds=unlinked)
    check = _fusion_check("c", "+", [(0, 240)], _cds_bins(models, unlinked))[1]
    assert check["reason"] == "unresolved_native_parent"
    assert check["loci"][0]["unique_bp"] == 0


def test_gtf_gene_links_and_anonymous_coding_segments(tmp_path):
    from twig.locus.annotation import _annotation
    from twig.locus.fusion import _cds_bins, _fusion_check

    path = tmp_path / "native.gtf"
    path.write_text(
        'c\tt\tCDS\t1\t100\t.\t+\t0\tgene_id "a"; transcript_id "a1";\n'
        'c\tt\tCDS\t1\t100\t.\t+\t0\tgene_id "a"; transcript_id "a2";\n'
        'c\tt\tCDS\t201\t300\t.\t+\t0\tgene_id "b";\n'
    )
    extra = []
    index = _cds_bins(_annotation(path, unlinked_cds=extra), extra)
    mids, check = _fusion_check("c", "+", [(0, 100), (200, 300)], index)
    assert mids == ["a1", "a2"]
    assert check["status"] == "possible_fusion"
    assert check["loci"] == [
        dict(gene="a", unique_bp=100, transcripts=["a1", "a2"]),
        dict(gene="b", unique_bp=100, transcripts=[]),
    ]


def test_distinct_selection_uses_coding_footprints_and_preserves_original_ranks():
    from twig.locus.targeted_rescue import _selected_ranks

    def chain(exons, contig="chr", strand="-"):
        return dict(contig=contig, strand=strand, exons=exons)

    first = chain([(200, 250), (0, 50)])
    half = chain([(0, 100)])
    intronic = chain([(80, 130)])
    ranks = [first, half, intronic]
    assert _selected_ranks(ranks, 2, False) == [1, 2]
    assert _selected_ranks(ranks, 2, True) == [1, 3]
    assert _selected_ranks(ranks, 1, True) == [1]
    assert _selected_ranks([], 2, True) == []
    assert _selected_ranks([first], 2, True) == [1]
    assert _selected_ranks([first, half, chain([(0, 10)])], 2, True) == [1, 2]
    for alt in [
        chain([(1, 101)]),
        chain([(0, 50)], "chr2"),
        chain([(0, 50)], strand="+"),
    ]:
        assert _selected_ranks([first, half, alt], 2, True) == [1, 3]


def test_one_per_locus_is_opt_in_and_requires_targeted_rescue():
    from twig.locus.locus_revise import run_locus_revise

    parser = get_parser_locus_revise()
    argv = [
        "-i",
        "aligned",
        "--groups",
        "OG1",
        "--rescue-assemblies",
        "A",
        "-o",
        "trial",
    ]
    assert not parser.parse_args(argv).one_per_locus
    assert parser.parse_args([*argv, "--one-per-locus"]).one_per_locus
    args = parser.parse_args(
        ["--manifest", "cases.json", "--one-per-locus", "-o", "trial"]
    )
    with pytest.raises(TwigError, match="require -i/--aligned"):
        run_locus_revise(args)


def test_second_locus_links_released_model_to_the_selected_chain(tmp_path, monkeypatch):
    from twig.locus import targeted_rescue as rescue

    dna = tmp_path / "target.fa"
    dna.write_text(">chr\n" + "ATG" * 100 + "\n")
    gff = tmp_path / "genes.gff"
    gff.write_text(
        "chr\ttest\tmRNA\t201\t290\t.\t+\t.\tID=tx;Parent=gene\n"
        "chr\ttest\tCDS\t201\t290\t.\t+\t0\tParent=tx\n"
    )
    inputs = {
        k: dict(path=str(p), sha256=digest_file(p))
        for k, p in [("genome", dna), ("gff", gff)]
    }
    hits = [
        dict(
            location=dict(contig="chr", strand="+"),
            features=[dict(start=a, end=b)],
            query_id="A__q",
            query_coverage=cov,
        )
        for a, b, cov in [(0, 90, 1), (0, 87, 0.96), (200, 290, 0.90)]
    ]
    monkeypatch.setattr(rescue, "_cached_stage", lambda *a: (tmp_path, {}))
    monkeypatch.setattr(rescue, "_command", lambda *a: None)
    monkeypatch.setattr(rescue, "_parse_miniprot", lambda *a: hits)
    args = Namespace(
        threads=1,
        timeout=10,
        max_genomic_candidates=2,
        one_per_locus=True,
        cache_mode="reuse",
    )
    chains, candidates = _discover(
        tmp_path, inputs, str(dna), args, tmp_path, {"A__q": "M" * 30}
    )
    assert [r["selected"] for r in chains] == [True, False, True]
    assert [(r["kind"], r["model"]) for r in candidates] == [
        ("projected", 1),
        ("projected", 3),
        ("released", "tx"),
    ]
    assert candidates[1]["parent_gene"] == candidates[2]["parent_gene"] == "gene"
    assert candidates[1]["sequence"] == candidates[2]["sequence"]
