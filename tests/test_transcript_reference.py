"""Regression tests for external genome placement and exploratory parent trials."""

import csv
import json

import pytest

from twig.cli.main import main as twig
from twig.locus.reference_ids import _check_reference_ids
from twig.locus.reference_projection import _catalog, _evaluate, _genome, _proteins
from twig.locus.transcript_review import _checked_baseline, _propose
from twig.seqlab.orthogroup_cds import _sha256
from twig.utils import TwigError


def test_reference_registration_and_physical_strand(tmp_path):
    for name, seq in [
        ("genome", ">chr\nTTACAT\n"),
        ("cds", ">alias_c\nATGTAA\n"),
        ("pep", ">alias_p\nM\n"),
    ]:
        (tmp_path / name).write_text(seq)
    (tmp_path / "gff").write_text(
        "chr\t.\tmRNA\t1\t6\t.\t-\t.\tID=tx;Parent=gene\n"
        "chr\t.\tCDS\t1\t6\t.\t-\t0\tParent=tx\n"
    )
    (tmp_path / "id_map").write_text(
        "transcript_id\tcds_id\tprotein_id\ntx\talias_c\talias_p\n"
    )
    files = {k: tmp_path / k for k in ("gff", "genome", "pep", "cds", "id_map")}
    reference = tmp_path / "ref.tsv"
    reference.write_text(
        "assembly\t" + "\t".join(files) + "\nReference\t" + "\t".join(files) + "\n"
    )
    samples = tmp_path / "sample.tsv"
    samples.write_text("assembly\tcds\nFocal\tcds\n")
    output = tmp_path / "prepared"
    assert (
        twig(
            f"prepare --samples {samples} --external-reference {reference} -o {output}"
        )
        == 0
    )
    receipt = json.loads((output / "prepare.json").read_text())
    assert set(receipt["assemblies"]) == {"Focal"}
    assert receipt["external_reference"]["files"]["pep"]["sha256"] == _sha256(
        files["pep"]
    )
    models, bins, exons = _catalog(files)
    assert models["alias_p"]["status"] == "verified"
    blast = tmp_path / "hits"
    blast.write_text("q\talias_p\t99\t1\t1\t1\t1\t1\t1\t50\t0\n")
    hits = _proteins(blast, models)
    paf = tmp_path / "hits.paf"
    paf.write_text("q\t6\t0\t6\t-\tchr\t6\t0\t6\t6\t6\t60\ttp:A:P\tAS:i:12\tcg:Z:6M\n")
    matches = _genome(paf, bins)
    assert (
        _evaluate("q", hits, matches, {}, exons, set())["disposition"]
        == "concordant_unique"
    )
    assert (
        _evaluate("q", hits, matches, {}, exons, {"alias_p"})["disposition"]
        == "reference_extraction_exception"
    )
    paf.write_text(paf.read_text().replace("\t-\t", "\t+\t"))
    assert (
        _evaluate("q", hits, _genome(paf, bins), {}, exons, set())["disposition"]
        != "concordant_unique"
    )
    blast.write_text(
        blast.read_text()
        + blast.read_text().replace("alias_p", "paralog").replace("\t50\t", "\t49\t")
    )
    assert (
        _evaluate(
            "q",
            _proteins(blast, dict(models, paralog={"gene": "other"})),
            matches,
            {},
            exons,
            set(),
        )["disposition"]
        == "competing_protein_loci"
    )


def test_prepare_links_reference_prefixes_with_sequence_support(tmp_path):
    models = [
        ("releaseg1", "ATGAAATAA", "+", 0),
        ("releaseg2", "TTAGGGCAT", "-", 0),
        ("releaseg3", "ATGG", "+", 0),
        ("releaseg4", "TGAAATAA", "+", 2),
        ("releaseg5", "ATGAAATAA", "+", 0),
        ("releaseg6", "ATGAATTAA", "+", 0),
        ("otherg6", "ATGAATTAA", "+", 0),
        ("singlepad", "ATGG", "+", 0),
    ]
    (tmp_path / "genome").write_text(
        ">chr\n" + "".join(row[1] for row in models) + "\n"
    )
    gff = []
    start = 1
    for tx, seq, strand, phase in models:
        end = start + len(seq) - 1
        gff.extend(
            [
                f"chr\t.\tmRNA\t{start}\t{end}\t.\t{strand}\t.\tID={tx};Parent=gene_{tx}",
                f"chr\t.\tCDS\t{start}\t{end}\t.\t{strand}\t{phase}\tParent={tx}",
            ]
        )
        start = end + 1
    (tmp_path / "gff").write_text("\n".join(gff) + "\n")
    (tmp_path / "cds").write_text(
        ">g1\nATGAAATAA\n>g2\nATGCCCTAA\n>g3\nATGGNN\n>g4\nNTGAAATAA\n"
        ">g5\nATGAAGTAA\n>g6\nATGAATTAA\n>pad\nATGGNN\n"
    )
    (tmp_path / "pep").write_text(
        ">g1\nMK\n>g2\nMP\n>g3\nMX\n>g4\nXK\n>g5\nMK\n>g6\nMN\n>pad\nMX\n"
    )
    files = {k: tmp_path / k for k in ("gff", "genome", "pep", "cds")}
    samples = tmp_path / "samples.tsv"
    (tmp_path / "sample.fa").write_text(">transcript\nATGTAA\n")
    samples.write_text("assembly\tcds\nFocal\tsample.fa\n")
    reference = tmp_path / "ref.tsv"

    def prepare(output, inputs):
        reference.write_text(
            "assembly\t"
            + "\t".join(inputs)
            + "\nReference\t"
            + "\t".join(inputs)
            + "\n"
        )
        assert twig(f"prepare -i {samples} -e {reference} -o {output}") == 0
        with (output / "reference-id-links.tsv").open(newline="") as stream:
            return {
                row["protein_id"]: row for row in csv.DictReader(stream, delimiter="\t")
            }

    output = tmp_path / "prepared"
    links = prepare(output, files)
    receipt = json.loads((output / "prepare.json").read_text())
    assert receipt["external_reference"]["id_links"]["linked"] == 4
    assert {pid: row["status"] for pid, row in links.items()} == {
        "g1": "linked_prefix_sequence",
        "g2": "linked_prefix_sequence",
        "g3": "linked_prefix_terminal_padding",
        "g4": "linked_prefix_terminal_padding",
        "g5": "prefix_sequence_unverified",
        "g6": "ambiguous_prefix_match",
        "pad": "unverified_prefix_padding",
    }
    assert _catalog(files)[0]["g2"]["status"] == "verified"
    assert _catalog(files)[0]["g3"]["status"] == "reference_qc_issue"

    id_map = tmp_path / "id_map"
    id_map.write_text("transcript_id\tcds_id\tprotein_id\nreleaseg6\tg6\tg6\n")
    mapped = prepare(tmp_path / "mapped", {**files, "id_map": id_map})
    assert mapped["g6"]["status"] == "linked_id_map"
    assert mapped["g6"]["transcript_id"] == "releaseg6"
    assert mapped["g1"]["status"] == "linked_prefix_sequence"


def test_review_recovers_only_documented_same_voucher_parent_conflict():
    winner = dict(
        pid="w",
        parent="cluster",
        parent_type="assembler",
        pre="retained",
        gene="A",
        protein="A.1",
        assembly="V",
        protein_scov=0.9,
        aa_start=0,
        aa_end=90,
        disposition="concordant_unique",
        isoform_winner="",
    )
    alt = dict(
        winner,
        pid="a",
        pre="excluded",
        protein_scov=0.7,
        gene="B",
        protein="B.1",
        aa_end=70,
        isoform_winner="w",
    )
    peer = dict(
        alt,
        pid="p",
        parent="other",
        pre="retained",
        protein_scov=0.2,
        aa_start=10,
        aa_end=30,
    )
    assert _propose([winner, alt, peer], {"V"}) == [
        (0, "a", "p", "w", "test_existing_parent")
    ]
    assert _propose([winner, alt, dict(peer, assembly="W")], {"V"}) == [
        (1, "a", "", "w", "test_distinct_parent")
    ]
    assert not _propose([winner, alt, dict(peer, protein="B.2")], {"V"})
    assert not _propose([winner, dict(alt, isoform_winner="elsewhere"), peer], {"V"})
    assert not _propose([winner, alt, peer], {"W"})
    assert (
        _propose(
            [dict(winner, protein_scov=0.55), dict(alt, gene="A", protein="A.1")], {"V"}
        )[0][-1]
        == "test_representative"
    )


def test_baseline_changes_rejected_before_review(tmp_path):
    group = "OG000001"
    folder = tmp_path / "twig-post" / group
    folder.mkdir(parents=True)
    cds = tmp_path / "cds.fa"
    cds.write_text(">x\nATG\n")
    (folder / "family.json").write_text(
        json.dumps(
            {
                "inputs": {"cds_sha256": _sha256(cds), "parent_sha256": None},
                "files": {"cds.fa": "wrong"},
                "copies": [],
            }
        )
    )
    with pytest.raises(TwigError, match="checksum"):
        _checked_baseline(tmp_path, {group: (cds, None)})


def test_complementary_fragments_must_be_on_distinct_assembled_transcripts():
    from twig.locus.transcript_review import _fragment_pairs

    first = dict(
        pid="orf1",
        family="OG1",
        assembly="A",
        parent="cluster1",
        protein="ref",
        disposition="concordant_unique",
        aa_start=0,
        aa_end=40,
        aa_target_len=100,
        protein_scov=0.40,
        source_contig="tx1",
    )
    second = dict(
        first,
        pid="orf2",
        parent="cluster2",
        aa_start=40,
        aa_end=80,
        source_contig="tx2",
    )
    assert len(list(_fragment_pairs([first, second]))) == 1
    for override in (
        dict(source_contig="tx1"),
        dict(source_contig=""),
        dict(assembly="B"),
        dict(aa_start=32),
        dict(disposition="competing_protein_loci"),
    ):
        assert not list(_fragment_pairs([first, dict(second, **override)]))


def test_reference_partial_aliases_and_explicit_override(tmp_path):
    files = {k: tmp_path / k for k in ("gff", "cds", "pep", "genome")}
    files["genome"].write_text(">chr\nATGTAAATGTAA\n")
    files["gff"].write_text(
        "chr\t.\tmRNA\t1\t6\t.\t+\t.\tID=t1;Parent=g1\n"
        "chr\t.\tCDS\t1\t6\t.\t+\t0\tParent=t1;ID=c1;protein_id=p1\n"
        "chr\t.\tmRNA\t7\t12\t.\t+\t.\tID=t2;Parent=g2\n"
        "chr\t.\tCDS\t7\t12\t.\t+\t0\tParent=t2\n"
    )
    # The second protein and CDS share a name, but neither name identifies a GFF model.
    files["cds"].write_text(">p2\nATGTAA\n>c1\nATGTAA\n")
    files["pep"].write_text(">p1\nM\n>p2\nM\n")
    samples = tmp_path / "samples.tsv"
    samples.write_text("assembly\tcds\nStudy\tcds\n")
    ref = tmp_path / "reference.tsv"
    ref.write_text("assembly\tgff\tgenome\tcds\tpep\nR\tgff\tgenome\tcds\tpep\n")
    out = tmp_path / "partial"
    assert twig(f"prepare --samples {samples} --external-reference {ref} -o {out}") == 0
    summary = json.loads((out / "prepare.json").read_text())["external_reference"][
        "id_links"
    ]
    assert (summary["linked"], summary["unresolved"]) == (1, 1)
    assert summary["by_status"] == {"linked_annotation": 1, "missing_gff_model": 1}
    models, _, _ = _catalog(files)
    assert (
        models["p1"]["status"] == "verified"
        and models["p2"]["status"] == "unresolved_id"
    )

    files["id_map"] = tmp_path / "aliases.tsv"
    files["id_map"].write_text("transcript_id\tcds_id\tprotein_id\nt2\tp2\tp2\n")
    report = tmp_path / "checked.tsv"
    summary = _check_reference_ids(files, "R", ref, report)
    assert summary["by_status"] == {"linked_annotation": 1, "linked_id_map": 1}
    assert summary["unresolved"] == 0
    with report.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    catalog, _, _ = _catalog(files)
    assert (
        [(r["protein_id"], r["transcript_id"], r["cds_id"]) for r in rows]
        == [
            (pid, catalog[pid]["transcript"], catalog[pid]["cds"])
            for pid in sorted(catalog)
        ]
        == [("p1", "t1", "c1"), ("p2", "t2", "p2")]
    )


@pytest.mark.parametrize(
    ("body", "problem"),
    [
        ("tx\tmissing\tpep", "unknown cds_id"),
        ("tx\tcds\tmissing", "unknown protein_id"),
        ("missing\tcds\tpep", "unknown transcript_id"),
        ("tx\tcds\tpep\ntx\tcds\tpep", "repeated"),
        ("tx\tcds", "malformed"),
    ],
)
def test_external_reference_rejects_invalid_map_rows(tmp_path, body, problem):
    files = {k: tmp_path / k for k in ("gff", "cds", "pep", "id_map")}
    files["gff"].write_text("chr\t.\tCDS\t1\t6\t.\t+\t0\tParent=tx\n")
    files["cds"].write_text(">cds\nATGTAA\n")
    files["pep"].write_text(">pep\nM\n")
    files["id_map"].write_text("transcript_id\tcds_id\tprotein_id\n" + body + "\n")
    out = tmp_path / "checks.tsv"
    with pytest.raises(TwigError, match=problem):
        _check_reference_ids(files, "R", tmp_path / "ref.tsv", out)
    assert not out.exists()


def test_ambiguous_reference_alias_is_not_chosen_by_file_order(tmp_path):
    files = {k: tmp_path / k for k in ("gff", "cds", "pep")}
    files["gff"].write_text(
        "".join(
            f"chr\t.\tCDS\t1\t6\t.\t+\t0\tParent={tx};protein_id=pep\n"
            for tx in ("b", "a")
        )
    )
    files["cds"].write_text(">a\nATGTAA\n>b\nATGTAA\n")
    files["pep"].write_text(">pep\nM\n")
    with pytest.raises(TwigError, match="linked 0/1"):
        _check_reference_ids(files, "R", tmp_path / "ref.tsv", tmp_path / "checks.tsv")
