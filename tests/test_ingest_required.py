"""search and graft accept only unchanged sheets written by twig ingest."""

import json

import pytest
from test_extract import _args, _panel

from twig.cli.main import main
from twig.seqlab.extract import run_extract

pytestmark = pytest.mark.ingest_required


@pytest.fixture
def ingested(tmp_path):
    genome, gff, aliases, _ = _panel(tmp_path)
    samples = tmp_path / "raw.tsv"
    samples.write_text(
        "taxon\tgenome\tgff\tseqid_map\n"
        f"A\t{genome.name}\t{gff.name}\t{aliases.name}\n"
        f"B\t{genome.name}\t{gff.name}\t{aliases.name}\n"
    )
    out = tmp_path / "ingested"
    run_extract(_args(samples, out))
    return tmp_path, samples, out / "samples.tsv"


def _search(sheet, out, capsys):
    code = main(f"search -i {sheet} -o {out} --plan")
    return code, capsys.readouterr().err


def test_raw_sheet_is_refused(ingested, capsys):
    tmp, raw, _ = ingested
    code, err = _search(raw, tmp / "s1", capsys)
    assert code == 1 and "was not written by twig ingest" in err
    code = main(f"graft -i {raw} -g families.tsv -o {tmp / 'g1'}")
    assert code == 1 and "was not written by twig ingest" in capsys.readouterr().err


def test_ingested_sheet_passes_until_an_input_changes(ingested, capsys):
    tmp, _, sheet = ingested
    from twig.utils.ingested import require_ingested

    assert require_ingested(sheet, "search")["format"] == "twig-ingest-v1"
    genome = tmp / "g.fa"
    genome.write_text(genome.read_text() + ">extra\nACGT\n")
    code, err = _search(sheet, tmp / "s2", capsys)
    assert code == 1 and "Input files changed after twig ingest" in err
    assert "A genome" in err and "B genome" in err


def test_edited_sheet_or_failed_checks_are_refused(ingested, capsys):
    tmp, _, sheet = ingested
    text = sheet.read_text()
    assert "\nB\t" in text
    sheet.write_text(text.replace("\nB\t", "\nC\t"))
    code, err = _search(sheet, tmp / "s3", capsys)
    assert code == 1 and "changed after twig ingest" in err
    receipt = sheet.parent / "ingest.json"
    data = json.loads(receipt.read_text())
    data["checks"]["passed"] = False
    receipt.write_text(json.dumps(data))
    code, err = _search(sheet, tmp / "s4", capsys)
    assert code == 1
