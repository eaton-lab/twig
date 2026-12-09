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
    table.write_text("family\ttaxon\nOG1\tA\nOG2\tB\n")
    parser = get_parser_locus_revise()
    args = parser.parse_args(["-i", "a", "--targets", str(table), "-o", "r"])
    assert _targets(args, ["OG1", "OG2"], ["A", "B"]) == [("OG1", "A"), ("OG2", "B")]
    args.groups = ["OG1"]
    with pytest.raises(TwigError, match="Choose"):
        _targets(args, ["OG1", "OG2"], ["A", "B"])
    args.groups = None
    table.write_text("family\ttaxon\nOG1\tA\nOG1\tA\n")
    with pytest.raises(TwigError, match="distinct"):
        _targets(args, ["OG1"], ["A"])


def test_rank_by_distinct_taxa_keep_competing_loci():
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
    assert (best["query_taxa"], best["overlaps"]) == (2, ["match"])
    assert (other["contig"], other["query_taxa"]) == ("chr1", 1)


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
        "protein_id\ttaxon\tcontig\tgene_id\nZ__9\tZ\tz\tg9\nA__1\tA\ta\tg1\n"
    )
    original = {"Z__9": "GGG", "A__1": "AAA"}
    candidate = dict(source="T.1", sequence="CCC", contig="chr2", parent_gene="g2")
    prep = dict(orthogroups={"selection": {"min_taxa": 2}}, samples={})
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
        dict(protein_id=pid, taxon="T", contig="chr2", gene_id="g2"),
    ]
    assert len(original) == 2
