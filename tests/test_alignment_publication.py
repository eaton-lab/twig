"""Regressions for interrupted public handoffs and corrupt per-family receipts."""

from pathlib import Path

import pytest

from twig.seqlab import alignment_publication as publication
from twig.seqlab.alignment_checkpoint import _Checkpoints


def _snapshot(root, name, value):
    scratch = root / name
    scratch.mkdir()
    for rel in publication._TABLES:
        (scratch / Path(rel).name).write_text(value)
    return scratch


def test_commit_interrupted_and_retried(tmp_path, monkeypatch):
    (tmp_path / "gene-trees").mkdir()
    previous = _snapshot(tmp_path, "before", "old")
    publication._publish(tmp_path, previous, {})
    pointer = tmp_path / ".align-summaries/current"
    pinned = pointer.resolve()
    source = tmp_path / "attempts/a/family/filtered.nt.fa"
    source.parent.mkdir(parents=True)
    source.write_text(">old\nAAA\n")
    real_switch = publication._switch

    def fail(path, target, scratch):
        assert path == pointer
        raise InterruptedError

    with monkeypatch.context() as m:
        m.setattr(publication, "_switch", fail)
        with pytest.raises(InterruptedError):
            publication._publish(
                tmp_path,
                _snapshot(tmp_path, "during", "new"),
                {"family": str(source.relative_to(tmp_path))},
            )
    assert all((tmp_path / rel).read_text() == "old" for rel in publication._TABLES)
    assert pointer.resolve() == pinned
    assert publication._switch is real_switch
    publication._publish(
        tmp_path,
        _snapshot(tmp_path, "after", "new"),
        {"family": str(source.relative_to(tmp_path))},
    )
    assert all((tmp_path / rel).read_text() == "new" for rel in publication._TABLES)
    assert all((pinned / rel).read_text() == "old" for rel in publication._TABLES)
    assert (pointer / "alignments/family/filtered.nt.fa").samefile(source)


@pytest.mark.parametrize("damaged", ["{", '{"identity":{},"stages":{"align-pre":{}}}'])
def test_invalid_checkpoint_preserved(tmp_path, damaged):
    store = tmp_path / ".align-checkpoints"
    store.mkdir()
    path = store / "family.json"
    path.write_text(damaged)
    checkpoint = _Checkpoints(tmp_path, "family", {})
    assert checkpoint.stages == {}
    assert next(store.glob("family.invalid-*.json")).read_text() == damaged


def test_reversed_bucket_records_export_identical_family_files(tmp_path):
    from twig.seqlab.orthogroup_cds import _write_bucket

    records = [
        b"OG1\tAssemblyA\tAssemblyA__b\tb\tchr1\tb\tb\tATGAAA\n",
        b"OG1\tAssemblyA\tAssemblyA__a\ta\tchr1\ta\ta\tATGTTT\n",
        b"OG1\tAssemblyB\tAssemblyB__a\ta\tchr2\ta\ta\tATGATT\n",
    ]
    for dirname, lines in (("first", records), ("second", reversed(records))):
        root = tmp_path / dirname
        root.mkdir()
        file = root / "batch"
        file.write_bytes(b"".join(lines))
        _write_bucket(0, file, {"OG1": (3, 2)}, root=root, with_parents=True)
    for path in ("batch.members", "OG1/input.cds.fa", "OG1/isoform-parents.tsv"):
        assert (tmp_path / "first" / path).read_bytes() == (
            tmp_path / "second" / path
        ).read_bytes()


def test_interrupted_migration_keeps_legacy_tables(tmp_path, monkeypatch):
    for rel in publication._TABLES:
        path = tmp_path / rel
        path.parent.mkdir(exist_ok=True)
        path.write_text("legacy")
    original = publication._switch

    def interrupt(path, target, scratch):
        if path == tmp_path / "copies.tsv":
            raise InterruptedError
        original(path, target, scratch)

    with monkeypatch.context() as m:
        m.setattr(publication, "_switch", interrupt)
        with pytest.raises(InterruptedError):
            publication._publish(tmp_path, _snapshot(tmp_path, "attempt1", "new"), {})
    assert all((tmp_path / rel).read_text() == "legacy" for rel in publication._TABLES)
    publication._publish(tmp_path, _snapshot(tmp_path, "attempt2", "new"), {})
    assert all((tmp_path / rel).read_text() == "new" for rel in publication._TABLES)
