"""Organelle contig detection and removal in twig ingest."""

import csv
import gzip
import json

import pytest
from test_extract import _args, _read

from twig.seqlab.extract import run_extract
from twig.seqlab.organelles import _name_kind, detect

_FLANK = "TTTTTTTTTT"


def _genome(tmp_path):
    """One nuclear gene, a plastid gene by description and a mito gene by name."""
    genome = tmp_path / "g.fa"
    genome.write_text(
        f">chr1\n{_FLANK}ATGAAACCCTGA{_FLANK}\n"
        f">NC_000932.1 Arabidopsis thaliana chloroplast, complete genome\n"
        f"{_FLANK}ATGGGGTAA{_FLANK}\n"
        f">ChrM\n{_FLANK}ATGCCCTAA{_FLANK}\n"
    )
    start, end = len(_FLANK) + 1, len(_FLANK) + 12
    rows = [
        "##gff-version 3",
        "##sequence-region NC_000932.1 1 29",
        "NC_000932.1\tRefSeq\tregion\t1\t29\t.\t+\t.\tID=NC_000932.1:1..29;genome=chloroplast",
        f"chr1\tt\tmRNA\t{start}\t{end}\t.\t+\t.\tID=nuc.t1",
        f"chr1\tt\tCDS\t{start}\t{end}\t.\t+\t0\tParent=nuc.t1",
    ]
    # The plastid gene is listed twice, as circular-genome exports often do.
    for _ in range(2):
        rows += [
            f"NC_000932.1\tt\tmRNA\t{start}\t{start + 8}\t.\t+\t.\tID=cp.t1",
            f"NC_000932.1\tt\tCDS\t{start}\t{start + 8}\t.\t+\t0\tParent=cp.t1",
        ]
    rows += [
        f"ChrM\tt\tmRNA\t{start}\t{start + 8}\t.\t+\t.\tID=mt.t1",
        f"ChrM\tt\tCDS\t{start}\t{start + 8}\t.\t+\t0\tParent=mt.t1",
    ]
    gff = tmp_path / "a.gff3"
    gff.write_text("\n".join(rows) + "\n")
    return genome, gff


@pytest.mark.parametrize(
    "name,kind",
    [
        ("ChrC", "plastid"),
        ("chrM", "mitochondrion"),
        ("Pt", "plastid"),
        ("Mt", "mitochondrion"),
        ("chloroplast", "plastid"),
        ("C", None),
        ("M", None),
        ("Chr1", None),
        ("C01", None),
        ("scaffold_12", None),
    ],
)
def test_contig_names(name, kind):
    assert _name_kind(name) == kind


def test_detect_reports_every_signal(tmp_path):
    genome, gff = _genome(tmp_path)
    found = detect(genome, gff)
    assert found["NC_000932.1"] == ("plastid", "fasta_description,gff_region")
    assert found["ChrM"] == ("mitochondrion", "seqid_name")
    assert "chr1" not in found
    # A seqid_map makes the GFF name and the FASTA name both match.
    renamed = detect(None, gff, {"ChrM": "mito_contig"})
    assert renamed["mito_contig"][0] == renamed["ChrM"][0] == "mitochondrion"


def _contigs(out):
    with (out / "review" / "organelles.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def test_derived_samples_drop_organelle_models(tmp_path):
    genome, gff = _genome(tmp_path)
    samples = tmp_path / "samples.tsv"
    samples.write_text(f"taxon\tgenome\tgff\nA\t{genome.name}\t{gff.name}\n")
    out = tmp_path / "out"
    run_extract(_args(samples, out))
    assert list(_read(out / "derived" / "A.pep.fa.gz")) == ["nuc.t1"]
    with gzip.open(out / "derived" / "A.gff3.gz", "rt") as stream:
        kept = {line.split("\t")[0] for line in stream if not line.startswith("#")}
    assert kept == {"chr1"}
    rows = _contigs(out)
    assert {(r["seqid"], r["kind"], r["action"]) for r in rows} == {
        ("NC_000932.1", "plastid", "removed"),
        ("ChrM", "mitochondrion", "removed"),
    }
    receipt = json.loads((out / "ingest.json").read_text())
    assert receipt["samples"]["A"]["counts"]["excluded_organelle"] == 2
    assert receipt["samples"]["A"]["organelles"]["ChrM"]["kind"] == "mitochondrion"

    keep = _args(samples, tmp_path / "keep")
    keep.keep_organelles = True
    run_extract(keep)
    # The repeated plastid model is still excluded as a duplicate ID.
    assert set(_read(tmp_path / "keep" / "derived" / "A.pep.fa.gz")) == {
        "nuc.t1",
        "mt.t1",
    }
    assert {r["action"] for r in _contigs(tmp_path / "keep")} == {"kept"}


def test_supplied_files_are_filtered_not_rederived(tmp_path):
    genome, gff = _genome(tmp_path)
    pep = tmp_path / "p.fa"
    pep.write_text(">nuc.t1\nMKP\n>cp.t1\nMG\n>mt.t1.p\nMP\n>orphan\nMW\n")
    cds = tmp_path / "c.fa"
    cds.write_text(
        ">nuc.t1\nATGAAACCCTGA\n>cp.t1\nATGGGGTAA\n>mt.t1\nATGCCCTAA\n>orphan\nATGTGGTAA\n"
    )
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "taxon\tgenome\tgff\tcds\tpep\n"
        f"A\t{genome.name}\t{gff.name}\t{cds.name}\t{pep.name}\n"
    )
    out = tmp_path / "out"
    run_extract(_args(samples, out))
    assert set(_read(out / "derived" / "A.pep.fa.gz")) == {"nuc.t1", "orphan"}
    assert set(_read(out / "derived" / "A.cds.fa.gz")) == {"nuc.t1", "orphan"}
    with (out / "samples.tsv").open() as stream:
        row = next(csv.DictReader(stream, delimiter="\t"))
    assert row["pep"] == "derived/A.pep.fa.gz"
    assert row["provided_pep"] == str(pep.resolve())
    assert row["gff"] == "derived/A.gff3.gz"
    with (out / "review" / "organelle-records.tsv").open() as stream:
        records = {
            (r["file"], r["record_id"]): r["status"]
            for r in csv.DictReader(stream, delimiter="\t")
        }
    assert records[("pep", "cp.t1")] == "organelle"
    assert records[("pep", "mt.t1.p")] == "organelle"
    assert records[("pep", "orphan")] == "unplaced"
    assert ("pep", "nuc.t1") not in records
    receipt = json.loads((out / "ingest.json").read_text())
    assert receipt["samples"]["A"]["organelle_filter"]["pep"] == {"removed": 2}
    assert receipt["samples"]["A"]["derived"] is False
