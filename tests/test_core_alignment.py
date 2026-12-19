"""Check that weak additions cannot move the established ortholog alignment."""

import json
import shutil
from argparse import Namespace
from pathlib import Path

import pytest
from twig.locus.annotation import _unique_fasta
from twig.seqlab.core_alignment import _assess, _guide, _options, _profile
from twig.seqlab.protein_alignment import _align_experimental
from twig.utils import TwigError


def _settings(**kwargs):
    return _options(Namespace(core_first=True, split_copies=True, **kwargs))


def test_validate_core_options():
    with pytest.raises(TwigError, match="split-copies"):
        _options(Namespace(core_first=True))
    with pytest.raises(TwigError, match="core-first"):
        _options(Namespace(add_after_core=["A"]))
    with pytest.raises(TwigError, match="fractions"):
        _settings(core_min_overlap=float("nan"))
    with pytest.raises(TwigError, match="fractions"):
        _settings(core_min_identity=0)
    members = {
        "a": dict(rank=2, support="anchors", assembly="A"),
        "b": dict(rank=2, support="anchors", assembly="B"),
        "c": dict(rank=1, support="supplemented", assembly="C"),
        "d": dict(rank=0, support="native", native_group="locus1", assembly="D"),
    }
    assert _guide(_settings(add_after_core=["B"]), members, {})["core"] == ["a", "d"]


def test_assembly_quorum_and_overlap():
    msa = {"a": "AACG", "b": "AACA", "c": "ATCA", "d": "ATCA"}
    samples = {"a": "X", "b": "Y", "c": "Z", "d": "Z"}
    assert _profile(msa, samples, 3) == ["A", "A", "C", "A"]
    samples["d"] = "W"
    assert _profile(msa, samples, 3) == ["A", None, "C", "A"]
    msa["b"] = "CAAC"
    samples["a"] = "Y"
    assert _profile(msa, samples, 3) == [None, "T", None, None]
    ref = ["A"] * 100 + [None] * 140
    options = _settings()
    assert _assess("A" * 40 + "-" * 200, ref, 25, options)["reason"] == "low_overlap"
    assert _assess("A" * 240, ref, 25, options)["reason"] == "low_overlap"
    assert _assess("G" * 90 + "-" * 150, ref, 25, options)["reason"] == "low_identity"
    assert (
        _assess("A" * 80 + "-" * 160, ref, 25, options)["placed_by"] == "addfragments"
    )


def _run(root, records, policy=None):
    root.mkdir()
    source = root / "input.nt.fa"
    source.write_text("".join(f">{name}\n{seq}\n" for name, seq in records.items()))
    args = Namespace(
        input=source,
        outpath=root / "aligned.nt.fa",
        engine="hybrid",
        seq_lr=None,
        max_refine_iter=-1,
    )
    guide = dict(_settings(), core=["A__1", "B__1", "C__1"], assembly_map=policy or {})
    _align_experimental(args, guide=guide)
    return (
        dict(_unique_fasta(args.outpath)) if args.outpath.exists() else {}
    ), json.loads(Path(str(args.outpath) + ".engine.json").read_text())


@pytest.mark.skipif(not shutil.which("mafft"), reason="requires MAFFT")
def test_fixed_core_real_mafft(tmp_path):
    unit = "GATTTTGCGACTTGGCGCGAACTGGATATCGATTACGCA"
    seq = "ATG" + unit * 7 + "TAA"
    core = {"A__1": seq, "B__1": seq[:45] + seq[51:], "C__1": seq}
    added = {
        "D__1": seq[:63] + "GGTGGT" + seq[63:],
        "E__1": seq[:42],
        "F__1": "AAG" * 90,
        "G__1": seq[:-6] + "NNC",
        "A__2": seq,
    }
    alone, _ = _run(tmp_path / "alone", core)
    output, receipt = _run(tmp_path / "first", core | added)
    repeat, _ = _run(tmp_path / "repeat", dict(reversed((core | added).items())))
    assert output == repeat
    assert set(output) == {*core, "D__1"}
    assert all(row.replace("-", "") == (core | added)[n] for n, row in output.items())
    assert receipt["placements"]["F__1"]["placed_by"] == "excluded"
    assert receipt["placements"]["G__1"]["reason"] == "uncertain_coding_frame"
    assert receipt["placements"]["A__2"]["shared"] == 0
    # Discard only new columns which are entirely empty in the original core.
    columns = list(zip(*(output[n] for n in core)))
    assert [col for col in columns if set(col) != {"-"}] == list(
        zip(*(alone[n] for n in core))
    )
    result, report = _run(tmp_path / "few", core, {"A": "same", "B": "same"})
    assert not result
    assert report["rejection"] == "too_few_independent_core_samples"
