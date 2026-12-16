"""Known-answer tests for deriving CDS and proteins from a genome and GFF."""

import csv
import gzip
import json
from argparse import Namespace

import pytest

from twig.seqlab.extract import run_extract
from twig.utils import TwigError

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _rc(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def _read(path):
    records, name = {}, None
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = ""
            else:
                records[name] += line.strip()
    return records


def _panel(tmp_path):
    """Build a genome with a two-exon plus gene, two isoforms and a minus gene."""
    # gene1: exon1 ATG AAA C | intron | exon2 CC TGA  -> ATGAAACCCTGA (M K P *)
    exon1, intron, exon2 = "ATGAAAC", "GTAAGTTTTTTAG", "CCTGA"
    flank = "TTTTTTTTTT"
    plus = flank + exon1 + intron + exon2 + flank
    # gene2 on minus strand encodes ATG GGG TAA (M G *)
    minus_cds = "ATGGGGTAA"
    chr2 = flank + _rc(minus_cds) + flank
    genome = tmp_path / "g.fa"
    genome.write_text(f">chr1 desc\n{plus}\n>chr2\n{chr2}\n")
    s1 = len(flank) + 1
    e1 = s1 + len(exon1) - 1
    s2 = e1 + len(intron) + 1
    e2 = s2 + len(exon2) - 1
    m1 = len(flank) + 1
    m2 = m1 + len(minus_cds) - 1
    lines = [
        "##gff-version 3",
        f"gffchr1\tt\tgene\t{s1}\t{e2}\t.\t+\t.\tID=g1",
        f"gffchr1\tt\tmRNA\t{s1}\t{e2}\t.\t+\t.\tID=g1.t1;Parent=g1",
        f"gffchr1\tt\tCDS\t{s1}\t{e1}\t.\t+\t0\tParent=g1.t1",
        f"gffchr1\tt\tCDS\t{s2}\t{e2}\t.\t+\t2\tParent=g1.t1",
        # A second isoform that starts one base into the first codon (phase 1).
        f"gffchr1\tt\tmRNA\t{s1}\t{e2}\t.\t+\t.\tID=g1.t2;Parent=g1",
        f"gffchr1\tt\tCDS\t{s1 + 1}\t{e1}\t.\t+\t2\tParent=g1.t2",
        f"gffchr1\tt\tCDS\t{s2}\t{e2}\t.\t+\t2\tParent=g1.t2",
        f"chr2\tt\tgene\t{m1}\t{m2}\t.\t-\t.\tID=g2",
        f"chr2\tt\tmRNA\t{m1}\t{m2}\t.\t-\t.\tID=g2.t1;Parent=g2",
        f"chr2\tt\tCDS\t{m1}\t{m2}\t.\t-\t0\tParent=g2.t1",
        # A model on a contig absent from the genome is excluded.
        "chrX\tt\tgene\t1\t9\t.\t+\t.\tID=g3",
        "chrX\tt\tmRNA\t1\t9\t.\t+\t.\tID=g3.t1;Parent=g3",
        "chrX\tt\tCDS\t1\t9\t.\t+\t0\tParent=g3.t1",
    ]
    gff = tmp_path / "a.gff3"
    gff.write_text("\n".join(lines) + "\n")
    aliases = tmp_path / "aliases.tsv"
    aliases.write_text("gff_seqid\tfasta_seqid\ngffchr1\tchr1\n")
    provided = tmp_path / "provided.cds.fa"
    provided.write_text(">other_id\nATGAAACCCTGA\n")
    return genome, gff, aliases, provided


def _args(samples, out, derive="missing"):
    return Namespace(
        samples=samples, output=out, derive=derive, workers=1, log_level="WARNING"
    )


def test_extract_known_answers(tmp_path):
    genome, gff, aliases, provided = _panel(tmp_path)
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "sample\ttaxon\tindividual\thaplotype\tgenome\tgff\tseqid_map\tcds\n"
        f"A_h1\tA\tv1\th1\t{genome.name}\t{gff.name}\t{aliases.name}\t{provided.name}\n"
    )
    out = tmp_path / "extracted"
    manifest = run_extract(_args(samples, out))
    cds = _read(out / "derived" / "A_h1.cds.fa.gz")
    pep = _read(out / "derived" / "A_h1.pep.fa.gz")
    assert cds["g1.t1"] == "ATGAAACCCTGA"
    assert pep["g1.t1"] == "MKP"
    # Phase 2 on the first CDS row trims TG from TGAAAC: AAAC + CCTGA.
    assert cds["g1.t2"] == "AAACCCTGA" and pep["g1.t2"] == "KP"
    assert cds["g2.t1"] == "ATGGGGTAA" and pep["g2.t1"] == "MG"
    assert "g3.t1" not in cds
    with (out / "derived" / "A_h1.models.tsv").open() as stream:
        models = {r["model_id"]: r for r in csv.DictReader(stream, delimiter="\t")}
    assert models["g3.t1"]["status"] == "excluded"
    assert "missing_genome_contig" in models["g3.t1"]["issues"]
    assert models["g1.t1"]["provided_cds"] == "identical"
    assert models["g2.t1"]["provided_cds"] == "differs"
    assert "initial_phase_2" in models["g1.t2"]["issues"]
    with manifest.open() as stream:
        row = next(csv.DictReader(stream, delimiter="\t"))
    assert row["pep"] == "derived/A_h1.pep.fa.gz"
    assert row["gff"] == "derived/A_h1.gff3.gz"
    assert row["provided_cds"] == str(provided.resolve())
    assert row["individual"] == "v1" and row["haplotype"] == "h1"
    with gzip.open(out / "derived" / "A_h1.gff3.gz", "rt") as stream:
        assert not any(line.startswith("gffchr1") for line in stream)
    receipt = json.loads((out / "extract.json").read_text())
    counts = receipt["samples"]["A_h1"]["counts"]
    assert counts["written"] == 3 and counts["excluded"] == 1
    assert counts["provided_cds_identical"] == 1


def test_complete_rows_pass_through_and_errors(tmp_path):
    genome, gff, aliases, provided = _panel(tmp_path)
    pep = tmp_path / "p.fa"
    pep.write_text(">x\nMKP\n")
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "taxon\tgenome\tgff\tseqid_map\tcds\tpep\n"
        f"A\t{genome.name}\t{gff.name}\t{aliases.name}\t{provided.name}\t{pep.name}\n"
        f"B\t{genome.name}\t{gff.name}\t{aliases.name}\t\t\n"
    )
    out = tmp_path / "out"
    run_extract(_args(samples, out))
    receipt = json.loads((out / "extract.json").read_text())
    assert receipt["samples"]["A"]["derived"] is False
    assert receipt["samples"]["B"]["derived"] is True
    with pytest.raises(TwigError, match="already exists"):
        run_extract(_args(samples, out))
    bad = tmp_path / "bad.tsv"
    bad.write_text(f"taxon\tgff\nC\t{gff.name}\n")
    with pytest.raises(TwigError, match="supply genome and gff"):
        run_extract(_args(bad, tmp_path / "out2"))
