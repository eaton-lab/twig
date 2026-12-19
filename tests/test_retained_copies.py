"""Retained transcripts remain separate even when their reference spans overlap."""

import csv
import json

import pytest

from twig.cli.main import main
from twig.locus.retained_copies import _pairs, _REQUIRED
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _row(p, start, end, **changes):
    row = dict(
        family="OG1",
        assembly="T",
        pid=p,
        parent=p,
        source_contig=p,
        parent_type="assembler",
        post="retained",
        disposition="concordant_unique",
        gene="gene",
        protein="ref",
        aa_start=str(start),
        aa_end=str(end),
        aa_target_len="100",
    )
    row.update(changes)
    return row


def test_pair_boundary_is_inclusive_and_independent_of_row_order():
    a = _row("A", 0, 89)
    b = _row("B", 80, 90)
    c = _row("C", 81, 91)
    pairs, retained, n = _pairs([c, b, a], {"T": "transcriptome"})
    assert [(x["first_id"], x["second_id"], x["overlap_aa"]) for x in pairs] == [
        ("A", "B", 9),
        ("B", "C", 9),
    ]
    assert n == 3 and retained["OG1"] == {"A", "B", "C"}


@pytest.mark.parametrize(
    "changes",
    [
        {"assembly": "T2"},
        {"family": "OG2"},
        {"post": "excluded"},
        {"disposition": "ambiguous"},
        {"protein": "other"},
        {"gene": "other"},
        {"parent": "A"},
        {"source_contig": "A"},
        {"source_contig": ""},
        {"parent_type": "annotation"},
    ],
)
def test_distinguishes_copy_and_reference_evidence(changes):
    rows = [_row("A", 0, 90), _row("B", 20, 60, **changes)]
    assert not _pairs(rows, {"T": "transcriptome", "T2": "transcriptome"})[0]
    assert not _pairs(rows, {"T": "genome", "T2": "genome"})[0]


def test_rejects_unusable_coordinates_and_duplicate_protein():
    row = _row("A", 0, 10)
    for bad in [
        dict(row, pid="B", aa_start="-1"),
        dict(row, pid="B", aa_end="nan"),
        row,
    ]:
        with pytest.raises(TwigError):
            _pairs([row, bad], {"T": "transcriptome"})


def test_public_report_and_review_keep_both_tips(tmp_path):
    base = tmp_path / "default"
    family = base / "twig-post/OG1"
    family.mkdir(parents=True)
    rel = "twig-post/OG1/filtered.nt.fa"
    fasta = base / rel
    fasta.write_text(">a\nATG\n>b\nATG\n")
    pin = digest_file(fasta)
    (family / "family.json").write_text(json.dumps({"files": {rel: pin}}))
    run = base / "run.json"
    run.write_text("{}")
    prep = tmp_path / "prepare.json"
    prep.write_text(json.dumps({"source_kind": {"T": "transcriptome"}}))
    placement = tmp_path / "placements.tsv"
    with placement.open("w") as f:
        w = csv.DictWriter(f, _REQUIRED.split(), delimiter="\t")
        w.writeheader()
        w.writerows([_row("a", 0, 100), _row("b", 10, 30)])
    (tmp_path / "review.json").write_text(
        json.dumps(
            {
                "status": "completed",
                "families": 1,
                "files": {"placements.tsv": digest_file(placement)},
                "baseline": str(base),
                "baseline_sha256": digest_file(run),
                "prepared": str(tmp_path),
                "prepared_sha256": digest_file(prep),
            }
        )
    )
    out = tmp_path / "flags"
    cmd = f"locus-revise --retained-copy-review {tmp_path}"
    assert main(f"{cmd} -o {out}") == 0
    assert json.loads((out / "summary.json").read_text())["pairs"] == 1
    (base / "families.tsv").write_text(
        f"orthogroup\tcoverage\tselected_alignment\tsha256\nOG1\teligible\t{rel}\t{pin}\n"
    )
    (base / "copies.tsv").write_text(
        "orthogroup\tprotein_id\tbaseline_status\tassembly\nOG1\ta\tretained\tT\nOG1\tb\tretained\tT\n"
    )
    reviews = tmp_path / "reviews.tsv"
    reviews.write_text("orthogroup\tdecision\treason\nOG1\tbaseline\tKeep both\n")
    evidence = out / "copy-evidence.tsv"
    review = (
        f"review apply --align {base} --reviews {reviews} --copy-evidence {evidence}"
    )
    hand = tmp_path / "handoff"
    assert main(f"{review} -o {hand}") == 0
    with (hand / "copies.tsv").open() as f:
        assert [
            (r["retained_copy_decision"], r["tree_included"])
            for r in csv.DictReader(f, delimiter="\t")
        ] == [("unresolved", "True")] * 2
    assert (hand / "gene-trees/alignments/OG1.nt.fa").read_bytes() == fasta.read_bytes()
    cli = f"--align {base}"
    issue = tmp_path / "worksheet"
    assert main(f"review worksheet {cli} --retained-copy-review {out} -o {issue}") == 0
    path = issue / "exceptions.tsv"
    with path.open() as f:
        entries = list(csv.DictReader(f, delimiter="\t"))
    family, first, second = entries
    assert (
        second["shared_callable"],
        second["copy_only_callable"],
        second["shorter_span_aa"],
    ) == ("3", "0", "20")
    family.update(decision="baseline", reason="Preserve both observations")
    first.update(decision="keep", reason="Concordant coverage")
    second.update(decision="sensitivity_only", reason="Test omission separately")
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, entries[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(entries)
    result = tmp_path / "applied"
    assert main(f"review apply {cli} --worksheet {path} -o {result}") == 0
    with (result / "copies.tsv").open() as f:
        assert [
            (r["retained_copy_decision"], r["tree_included"])
            for r in csv.DictReader(f, delimiter="\t")
        ] == [("keep", "True"), ("sensitivity_only", "True")]
    evidence.write_text(evidence.read_text().replace(pin, "stale"))
    assert main(f"{review} -o {tmp_path}/invalid") != 0
    assert not (tmp_path / "invalid").exists()
    placement.write_text(placement.read_text() + "\n")
    assert main(f"{cmd} -o {tmp_path}/bad") != 0
    assert not (tmp_path / "bad").exists()
