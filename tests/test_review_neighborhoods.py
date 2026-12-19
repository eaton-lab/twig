"""Native flank evidence is advisory and bound to specific retained copies."""

import random
from shutil import which

import pytest

from twig.review.native import _bound_neighborhoods
from twig.review.native_flanks import _compare
from twig.review.native_windows import _collect
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


@pytest.mark.skipif(not (which("blastn") and which("blastp")), reason="needs BLAST+")
def test_native_chromosomes_and_reverse_strand(tmp_path):
    rng = random.Random(112)
    dna = list("".join(rng.choices("ACGT", k=52000)))
    lo = 26001
    codons = ["GAT", "TAC", "GCT", "AAA", "CGT", "TTC", "CAC", "TGG", "ATG", "GGT"]
    genes = []
    for i, start in enumerate((22001, lo, 30201)):
        seq = "".join(rng.choices(codons, k=60))
        dna[start - 1 : start + 179] = seq
        genes.append((i, start, start + 179))
    seq = "".join(dna)
    fna = tmp_path / "seq.fa"
    fna.write_text(
        ">A\n"
        + seq
        + "\n>B\n"
        + seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        + "\n"
    )
    gff = tmp_path / "native.gff"
    with gff.open("w") as f:
        for ct in "AB":
            f.write(f"{ct}\t.\tregion\t1\t52000\t.\t+\t.\tID={ct};chromosome=chr{ct}\n")
            for i, start, end in genes:
                strand = "+"
                if ct == "B":
                    strand = "-"
                    start, end = 52001 - end, 52001 - start
                gid = f"{ct}{i}"
                for typ, att in [
                    ("gene", f"ID={gid}"),
                    ("mRNA", f"ID=t{gid};Parent={gid}"),
                    ("CDS", f"Parent=t{gid}"),
                ]:
                    f.write(f"{ct}\t.\t{typ}\t{start}\t{end}\t.\t{strand}\t0\t{att}\n")
    files = {
        k: dict(path=str(v), sha256=digest_file(v))
        for k, v in (("genome", fna), ("gff", gff))
    }
    windows = _collect(
        files, [dict(contig_a="A", gene_a="A1", contig_b="B", gene_b="B1")]
    )
    result = _compare(tmp_path, windows["A", "A1"], windows["B", "B1"])
    assert result["result"] == "Shared block on both sides"
    assert [r["chromosome"] for r in result["loci"]] == ["chrA", "chrB"]
    assert all(v["coverage"] == v["identity"] == 1 for v in result["flanks"].values())
    assert [r["offset_b"] for r in result["neighbors"]] == [-1, 1]


def test_evidence_binding_rejects_wrong_locus_and_new_alignment():
    item = dict(
        seqs=dict(a="AAA", b="AAA"),
        copies={p: {"assembly": "T"} for p in "ab"},
        source_parents={p: dict(kind="gff", contig=p, gene="g" + p) for p in "ab"},
    )
    pair = dict(
        copies=["a", "b"], sample="T", loci=[dict(contig=p, gene="g" + p) for p in "ab"]
    )
    record = dict(receipt="old", pairs=[pair])
    assert _bound_neighborhoods(record, "old", item) == [pair]
    with pytest.raises(TwigError, match="receipt"):
        _bound_neighborhoods(record, "new", item)
    pair["loci"][1]["gene"] = "other"
    with pytest.raises(TwigError, match="coordinates"):
        _bound_neighborhoods(record, "old", item)
