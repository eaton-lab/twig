"""Sample sheet columns, deprecated aliases and identity labels."""

import csv

import pytest
from test_extract import _args, _panel

from twig.seqlab.extract import run_extract
from twig.seqlab.sheet_schema import normalize
from twig.utils import TwigError


def _norm(rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    rows = [{f: row.get(f, "") for f in fields} for row in rows]
    return normalize(fields, rows, "s.tsv")


def test_id_and_haplotype_build_assembly_labels():
    fields, rows, notes = _norm(
        [
            {"id": "s1", "haplotype": "1", "pep": "a"},
            {"id": "s1", "haplotype": "2", "pep": "b"},
            {"id": "s2", "haplotype": "hap1", "pep": "c"},
            {"id": "s3", "pep": "d"},
        ]
    )
    assert not notes
    assert [r["sample"] for r in rows] == ["s1_h1", "s1_h2", "s2_hap1", "s3"]
    assert all(r["taxon"] == r["individual"] == r["id"] for r in rows)
    assert fields[:5] == ["id", "haplotype", "taxon", "sample", "individual"]


def test_unphased_sheets_need_no_internal_sample_column():
    fields, rows, _ = _norm([{"id": "A", "pep": "a"}, {"id": "B", "pep": "b"}])
    assert "sample" not in fields and rows[0]["taxon"] == "A"


@pytest.mark.parametrize(
    "rows,error",
    [
        ([{"id": "A"}, {"id": "A"}], "several rows"),
        (
            [{"id": "A", "haplotype": "1"}, {"id": "A", "haplotype": "1"}],
            "same haplotype",
        ),
        ([{"id": "A__x"}], "no '__'"),
        ([{"id": "A", "genetic_code": "2"}], "reassigns codons"),
        ([{"id": "A", "source_kind": "rna"}], "source_kind must be one of"),
        ([{"pep": "a"}], "needs an id column"),
    ],
)
def test_invalid_identity_and_values(rows, error):
    with pytest.raises(TwigError, match=error):
        _norm(rows)


def test_deprecated_and_unknown_columns_warn():
    fields, rows, notes = _norm(
        [
            {
                "taxon": "A",
                "annotation": "a.gff",
                "proteins": "10",
                "compartment": "nuclear",
                "sex": "male",
                "assembler_parent_mpa": "x",
            }
        ]
    )
    text = " ".join(notes)
    assert "'taxon' is deprecated; use id" in text
    assert "'annotation' is deprecated; use gff" in text
    assert "'proteins' is deprecated and ignored" in text
    assert "Did you mean assembler_parent_map?" in text
    assert rows[0]["id"] == "A" and rows[0]["gff"] == "a.gff"
    assert not {"annotation", "proteins", "compartment", "sex"} & set(fields)
    # Unknown columns are kept for the user.
    assert "assembler_parent_mpa" in fields


def test_old_phased_sheets_convert_but_never_merge_individuals():
    _, rows, notes = _norm(
        [
            {"sample": "A1", "taxon": "A", "individual": "v1", "haplotype": "1"},
            {"sample": "A2", "taxon": "A", "individual": "v1", "haplotype": "2"},
        ]
    )
    assert [r["sample"] for r in rows] == ["A_h1", "A_h2"]
    assert any("'sample' is deprecated" in n for n in notes)
    with pytest.raises(TwigError, match="no longer merges individuals"):
        _norm(
            [
                {"sample": "A1", "taxon": "A", "individual": "v1"},
                {"sample": "A2", "taxon": "A", "individual": "v2"},
            ]
        )


def test_ingest_accepts_its_own_output(tmp_path):
    genome, gff, aliases, _ = _panel(tmp_path)
    sheet = tmp_path / "samples.tsv"
    sheet.write_text(
        "id\thaplotype\tgenome\tgff\tseqid_map\tgenetic_code\n"
        f"A\t1\t{genome.name}\t{gff.name}\t{aliases.name}\t11\n"
        f"A\t2\t{genome.name}\t{gff.name}\t{aliases.name}\t11\n"
    )
    first = run_extract(_args(sheet, tmp_path / "one"))
    with first.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert [r["sample"] for r in rows] == ["A_h1", "A_h2"]
    assert (tmp_path / "one" / "derived" / "A_h1.pep.fa.gz").is_file()
    second = run_extract(_args(first, tmp_path / "two"))
    with second.open() as stream:
        again = list(csv.DictReader(stream, delimiter="\t"))
    assert [r["sample"] for r in again] == ["A_h1", "A_h2"]
