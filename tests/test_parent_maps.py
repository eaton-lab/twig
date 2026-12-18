"""Isoform parent maps and the missing-Corset warning in twig ingest."""

import csv

import pytest
from test_extract import _args

from twig.seqlab.extract import run_extract
from twig.seqlab.parent_maps import NAMING_RULES, _genes, _near_copies
from twig.utils import TwigError

_CODONS = {"M": "ATG", "K": "AAA", "P": "CCC", "G": "GGG", "W": "TGG", "L": "CTG"}


def _transcriptome(tmp_path, proteins, extra=""):
    """Write PEP and matching CDS for ORF proteins and a one-row sheet."""
    pep = tmp_path / "t.pep.fa"
    cds = tmp_path / "t.cds.fa"
    pep.write_text("".join(f">{p}\n{s}\n" for p, s in proteins.items()))
    cds.write_text(
        "".join(
            f">{p}\n{''.join(_CODONS[a] for a in s)}TAA\n" for p, s in proteins.items()
        )
    )
    sheet = tmp_path / "samples.tsv"
    head = value = ""
    if extra:
        key, path = extra.split("=", 1)
        head, value = f"\t{key}", f"\t{path}"
    sheet.write_text(
        f"taxon\tpep\tcds\tsource_kind{head}\n"
        f"T\t{pep.name}\t{cds.name}\ttranscriptome{value}\n"
    )
    return sheet


def _report(out):
    with (out / "review" / "parent-maps.tsv").open() as stream:
        return next(csv.DictReader(stream, delimiter="\t"))


_TRINITY = {
    "TRINITY_DN1_c0_g1_i1.p1": "MKPGW",
    "TRINITY_DN1_c0_g1_i2.p1": "MKPGL",
    "TRINITY_DN2_c0_g1_i1.p1": "MLLWG",
}


@pytest.mark.parametrize(
    "transcript,rule,gene",
    [
        ("TRINITY_DN1_c0_g1_i2", "Trinity", "TRINITY_DN1_c0_g1"),
        ("NODE_7_length_2100_cov_8.12_g3_i1", "rnaSPAdes", "g3"),
        ("Locus_12_Transcript_3/5_Confidence_0.750_Length_1234", "Oases", "Locus_12"),
        ("Arath5EVm000123t2", "EvidentialGene", "Arath5EVm000123"),
    ],
)
def test_builtin_naming_rules(transcript, rule, gene):
    assert NAMING_RULES[rule].fullmatch(transcript)["gene"] == gene
    assert _genes([transcript]) == (rule, {transcript: gene})


def test_retained_isoforms_warn_unless_collapsed(tmp_path):
    sheet = _transcriptome(tmp_path, _TRINITY)
    run_extract(_args(sheet, tmp_path / "out"))
    row = _report(tmp_path / "out")
    assert row["naming_rule"] == "Trinity"
    assert (row["assembler_genes"], row["genes_with_isoforms"]) == ("2", "1")
    assert row["status"] == "isoforms_retained"

    sheet = _transcriptome(tmp_path, _TRINITY, "isoforms=collapsed")
    run_extract(_args(sheet, tmp_path / "quiet"))
    assert _report(tmp_path / "quiet")["status"] == "collapsed_by_user"


def test_unrecognized_names_use_near_copies(tmp_path):
    long = "M" + "K" * 40 + "P" * 20
    proteins = {"a1": long + "GW", "a2": long + "LL", "b1": "MW" * 31}
    assert _near_copies(proteins) == 2
    sheet = _transcriptome(tmp_path, proteins)
    run_extract(_args(sheet, tmp_path / "out"))
    row = _report(tmp_path / "out")
    assert row["naming_rule"] == "" and row["near_copy_proteins"] == "2"
    assert row["status"] == "near_copies"


def test_corset_clusters_become_a_parent_map(tmp_path):
    clusters = tmp_path / "clusters.txt"
    clusters.write_text(
        "TRINITY_DN1_c0_g1_i1\tCluster-0.0\n"
        "TRINITY_DN1_c0_g1_i2\tCluster-0.1\n"
        "TRINITY_DN2_c0_g1_i1\tCluster-1.0\n"
        "TRINITY_DN3_c0_g1_i1\tCluster-2.0\n"
    )
    sheet = _transcriptome(tmp_path, _TRINITY, f"corset_clusters={clusters.name}")
    out = tmp_path / "out"
    run_extract(_args(sheet, out))
    row = _report(out)
    assert row["map_source"] == "corset_clusters" and row["status"] == "checked"
    assert (row["with_parent"], row["without_parent"], row["parents"]) == (
        "3",
        "0",
        "3",
    )
    assert row["genes_split_by_parent"] == "1"
    with (out / "samples.tsv").open() as stream:
        sample = next(csv.DictReader(stream, delimiter="\t"))
    assert sample["assembler_parent_map"] == "derived/T.parents.tsv"
    assert sample["provided_corset_clusters"] == str(clusters.resolve())
    assert sample["corset_clusters"] == ""
    with (out / "derived" / "T.parents.tsv").open() as stream:
        parents = {
            r["protein_id"]: r["parent_id"]
            for r in csv.DictReader(stream, delimiter="\t")
        }  # noqa: E501
    assert parents["TRINITY_DN1_c0_g1_i2.p1"] == "Cluster-0.1"


@pytest.mark.parametrize(
    "text,error",
    [
        ("TRINITY_DN1_c0_g1_i1\tCluster-0\nTRINITY_DN1_c0_g1_i1\tCluster-1\n", "twice"),
        ("TRINITY_DN1_c0_g1_i1\t \n", "expected a transcript and a cluster"),
        ("OTHER_1\tCluster-0\nOTHER_2\tCluster-1\n", "belongs to this sample"),
    ],
)
def test_bad_corset_files(tmp_path, text, error):
    clusters = tmp_path / "clusters.txt"
    clusters.write_text(text)
    sheet = _transcriptome(tmp_path, _TRINITY, f"corset_clusters={clusters.name}")
    with pytest.raises(TwigError, match=error):
        run_extract(_args(sheet, tmp_path / "out"))


def test_parent_map_must_name_this_samples_proteins(tmp_path):
    parents = tmp_path / "parents.tsv"
    parents.write_text("protein_id\tparent_id\nTRINITY_DN9_c0_g1_i1.p1\tCluster-0\n")
    sheet = _transcriptome(tmp_path, _TRINITY, f"assembler_parent_map={parents.name}")
    with pytest.raises(TwigError, match="not a protein of this sample"):
        run_extract(_args(sheet, tmp_path / "out"))
    parents.write_text("protein_id\tparent_id\nTRINITY_DN1_c0_g1_i1.p1\tCluster-0\n")
    run_extract(_args(sheet, tmp_path / "ok"))
    row = _report(tmp_path / "ok")
    assert (row["with_parent"], row["without_parent"]) == ("1", "2")
