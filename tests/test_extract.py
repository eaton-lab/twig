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


def _args(samples, out, derive="missing", skip=None):
    return Namespace(
        samples=samples,
        output=out,
        derive=derive,
        workers=1,
        log_level="WARNING",
        exclude_seqids=skip,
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
    assert row["id"] == "A" and row["haplotype"] == "h1"
    assert row["assembly"] == "A_h1"
    assert not {"taxon", "sample", "individual"} & set(row)
    with gzip.open(out / "derived" / "A_h1.gff3.gz", "rt") as stream:
        assert not any(line.startswith("gffchr1") for line in stream)
    receipt = json.loads((out / "ingest.json").read_text())
    counts = receipt["assemblies"]["A_h1"]["counts"]
    assert counts["written"] == 3 and counts["excluded"] == 1
    assert counts["provided_cds_identical"] == 1


def test_complete_rows_pass_through_and_errors(tmp_path):
    genome, gff, aliases, provided = _panel(tmp_path)
    pep = tmp_path / "p.fa"
    pep.write_text(">other_id\nMKP\n")
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "id\tgenome\tgff\tseqid_map\tcds\tpep\n"
        f"A\t{genome.name}\t{gff.name}\t{aliases.name}\t{provided.name}\t{pep.name}\n"
        f"B\t{genome.name}\t{gff.name}\t{aliases.name}\t\t\n"
    )
    out = tmp_path / "out"
    run_extract(_args(samples, out))
    receipt = json.loads((out / "ingest.json").read_text())
    assert receipt["assemblies"]["A"]["derived"] is False
    assert receipt["assemblies"]["B"]["derived"] is True
    assert receipt["checks"]["passed"]
    assert receipt["checks"]["proteins"] == {"A": 1, "B": 3}
    assert receipt["sheet"]["path"] == "samples.tsv"
    # Every file named in the completed sheet is pinned, supplied or derived.
    assert set(receipt["files"]["A"]) >= {"genome", "gff", "cds", "pep"}
    assert receipt["files"]["B"]["pep"]["path"] == "derived/B.pep.fa.gz"
    assert (out / "review" / "id-link-review.tsv").is_file()
    with pytest.raises(TwigError, match="already exists"):
        run_extract(_args(samples, out))
    # A supplied protein with no matching CDS is reported and the sheet refused.
    pep.write_text(">x\nMKP\n")
    with pytest.raises(TwigError, match="Unresolved protein-to-CDS links"):
        run_extract(_args(samples, tmp_path / "unlinked"))
    receipt = json.loads((tmp_path / "unlinked" / "ingest.json").read_text())
    assert receipt["checks"]["unresolved_links"] == {"A": 1}
    bad = tmp_path / "bad.tsv"
    bad.write_text(f"id\tgff\nC\t{gff.name}\n")
    with pytest.raises(TwigError, match="supply genome and gff"):
        run_extract(_args(bad, tmp_path / "out2"))


def test_coge_parentless_cds_and_missing_phases(tmp_path):
    """CoGe exports list some CDS without Parent, gene or mRNA rows, and no phases."""
    flank = "TTTTTTTTTT"
    exon1, intron, exon2 = "ATGAAAC", "GTAAGTTTTTTAG", "CCTGA"
    partial = "AATGAATAAATAA"  # frames 0 and 2 have internal stops; frame 1 is MNK
    chrom = flank + exon1 + intron + exon2 + flank + partial + flank
    genome = tmp_path / "g.fa"
    genome.write_text(f">lcl|1A\n{chrom}\n")
    s1 = len(flank) + 1
    e1 = s1 + len(exon1) - 1
    s2 = e1 + len(intron) + 1
    e2 = s2 + len(exon2) - 1
    p1 = e2 + len(flank) + 1
    p2 = p1 + len(partial) - 1
    gff = tmp_path / "coge.gff"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                f"1A\tCoGe\tgene\t{p1}\t{p2}\t.\t+\t.\tID=g2",
                f"1A\tCoGe\tmRNA\t{p1}\t{p2}\t.\t+\t.\tID=g2.mRNA1;Parent=g2;"
                "Alias=g2,g2-mRNA-1",
                # Parentless rows: g1 has no gene or mRNA, g2 links by alias.
                f"1A\tCoGe\tCDS\t{s1}\t{e1}\t.\t+\t.\tID=g1-mRNA-1;Alias=g1-mRNA-1",
                f"1A\tCoGe\tCDS\t{s2}\t{e2}\t.\t+\t.\tID=g1-mRNA-1.CDS2;"
                "Alias=g1-mRNA-1",
                f"1A\tCoGe\tCDS\t{p1}\t{p2}\t.\t+\t.\tID=g2-mRNA-1;Alias=g2-mRNA-1",
            ]
        )
        + "\n"
    )
    aliases = tmp_path / "aliases.tsv"
    aliases.write_text("1A\tlcl|1A\n")
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        f"id\tgenome\tgff\tseqid_map\nP\t{genome.name}\t{gff.name}\t{aliases.name}\n"
    )
    out = tmp_path / "out"
    run_extract(_args(samples, out))
    cds = _read(out / "derived" / "P.cds.fa.gz")
    pep = _read(out / "derived" / "P.pep.fa.gz")
    assert cds["g1-mRNA-1"] == "ATGAAACCCTGA" and pep["g1-mRNA-1"] == "MKP"
    assert pep["g2.mRNA1"] == "MNK"
    with gzip.open(out / "derived" / "P.gff3.gz", "rt") as stream:
        rows = [line.rstrip("\n").split("\t") for line in stream if "\t" in line]
    assert all(r[0] == "lcl|1A" for r in rows)
    inferred = [r for r in rows if "twig_inferred_parent=true" in r[8]]
    assert {r[2] for r in inferred} == {"gene", "mRNA"}
    assert any(r[8].startswith("ID=g1;") for r in inferred)
    cds_rows = [r for r in rows if r[2] == "CDS"]
    # g1: phase 0 then 2; g2 starts one base before its first codon.
    assert [r[7] for r in cds_rows] == ["0", "2", "1"]
    assert cds_rows[2][8].endswith("Parent=g2.mRNA1")
    receipt = json.loads((out / "ingest.json").read_text())
    entry = receipt["assemblies"]["P"]
    assert entry["normalized_gff"]["inferred_transcripts"] == 1
    assert entry["counts"]["phase_inferred"] == 2
    # The normalized GFF round-trips with explicit phases.
    second = tmp_path / "again.tsv"
    second.write_text(
        f"id\tgenome\tgff\nP\t{genome}\t{out / 'derived' / 'P.gff3.gz'}\n"
    )
    run_extract(_args(second, tmp_path / "again"))
    assert _read(tmp_path / "again" / "derived" / "P.cds.fa.gz") == cds


def test_exclude_seqids(tmp_path):
    genome, gff, aliases, provided = _panel(tmp_path)
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        f"id\tgenome\tgff\tseqid_map\nA\t{genome.name}\t{gff.name}\t{aliases.name}\n"
    )
    out = tmp_path / "out"
    run_extract(_args(samples, out, skip=["chr2"]))
    assert set(_read(out / "derived" / "A.pep.fa.gz")) == {"g1.t1", "g1.t2"}
    counts = json.loads((out / "ingest.json").read_text())["assemblies"]["A"]["counts"]
    assert counts["excluded_seqid"] == 1 and counts["excluded"] == 2


def _wrong_phase_panel(tmp_path, extra=""):
    """25 single-exon genes that start at ATG but carry GFF phase 2."""
    gene = "ATGAATGAAAAATAG"  # MNEK*; skipping two bases gives E*KI
    spacer = "TTTTTTTTTT"
    chrom = spacer + "".join(gene + spacer for _ in range(25))
    genome = tmp_path / "g.fa"
    genome.write_text(f">c1\n{chrom}\n")
    lines = ["##gff-version 3"]
    for i in range(25):
        start = len(spacer) + 1 + i * (len(gene) + len(spacer))
        end = start + len(gene) - 1
        lines += [
            f"c1\tx\tgene\t{start}\t{end}\t.\t+\t.\tID=g{i}",
            f"c1\tx\tmRNA\t{start}\t{end}\t.\t+\t.\tID=g{i}.t;Parent=g{i}",
            f"c1\tx\tCDS\t{start}\t{end}\t.\t+\t2\tParent=g{i}.t",
        ]
    gff = tmp_path / "a.gff3"
    gff.write_text("\n".join(lines) + "\n")
    samples = tmp_path / "samples.tsv"
    head = "id\tgenome\tgff" + ("\tcds_phase" if extra else "")
    samples.write_text(f"{head}\nW\tg.fa\ta.gff3{chr(9) + extra if extra else ''}\n")
    return samples


def test_wrong_phase_column_detected_then_inferred(tmp_path, monkeypatch):
    from twig.seqlab import extract

    messages = []
    monkeypatch.setattr(
        extract.logger, "warning", lambda text, *a: messages.append(text.format(*a))
    )
    samples = _wrong_phase_panel(tmp_path)
    out = tmp_path / "gff"
    run_extract(_args(samples, out))
    entry = json.loads((out / "ingest.json").read_text())["assemblies"]["W"]
    assert entry["phase_policy"] == "gff"
    assert entry["counts"]["gff_phase_suspect"] == 25
    assert entry["counts"]["internal_stop"] == 25
    assert any("cds_phase=infer" in m for m in messages)

    fixed = tmp_path / "fixed"
    fixed.mkdir()
    samples = _wrong_phase_panel(fixed, extra="infer")
    run_extract(_args(samples, fixed / "out"))
    entry = json.loads((fixed / "out" / "ingest.json").read_text())["assemblies"]["W"]
    assert entry["phase_policy"] == "infer"
    assert entry["counts"]["phase_changed"] == 25
    assert entry["counts"]["internal_stop"] == 0
    assert set(_read(fixed / "out" / "derived" / "W.pep.fa.gz").values()) == {"MNEK"}
    with gzip.open(fixed / "out" / "derived" / "W.gff3.gz", "rt") as stream:
        phases = {line.split("\t")[7] for line in stream if "\tCDS\t" in line}
    assert phases == {"0"}

    bad = tmp_path / "bad"
    bad.mkdir()
    with pytest.raises(TwigError, match="cds_phase must be one of gff, infer"):
        run_extract(_args(_wrong_phase_panel(bad, extra="maybe"), bad / "out"))
