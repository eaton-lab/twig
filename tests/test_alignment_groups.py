"""Parent-preserving profile guidance for managed alignment."""

import json
import shutil

import pytest
from twig.cli.subcommands import get_parser_align_cds
from twig.locus.annotation import _unique_fasta
from twig.seqlab import protein_alignment
from twig.seqlab.align_cds import run_align_cds
from twig.seqlab.alignment_groups import _guided_msa, _load_guides
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


@pytest.mark.skipif(not shutil.which("mafft"), reason="requires MAFFT")
def test_guided_stage_provenance_and_projection(tmp_path):
    sequences = {
        n + "__x": s
        for n, s in zip(
            "ABCDE",
            [
                "ATGTTTCCGTCTCTATAT",
                "ATGTTTCCGCTATAT",
                "ATGATCGTCCAGGAG",
                "ATGATCCAGGAG",
                "ATGCAGGAG",
            ],
        )
    }
    source = tmp_path / "test.fa"
    source.write_text("".join(f">{n}\n{s}\n" for n, s in sequences.items()))
    output = tmp_path / "result.fa"
    args = get_parser_align_cds().parse_args(
        ["-i", str(source), "-o", str(output), "--engine", "mafft-protein"]
    )
    guide = dict(
        child=dict(zip(sequences, "aacce")),
        eligible=["a", "c"],
        inflation=2.0,
        hgt_at_risk=1,
    )
    run_align_cds(args, guide=guide)
    assert {n: s.replace("-", "") for n, s in _unique_fasta(output)} == sequences
    receipt = json.loads((tmp_path / "result.fa.engine.json").read_text())[
        "family_calibration"
    ]
    assert receipt["used"] and receipt["unconstrained"] == 1
    assert receipt["profiles"] == {"a": 2, "c": 2}
    assert (
        json.loads(
            next(tmp_path.glob("result.fa.provenance/*/manifest.json")).read_text()
        )["context"]["guide"]
        == guide
    )
    with pytest.raises(TwigError, match="different engine, settings or inputs"):
        run_align_cds(args)


def test_fallback_and_broken_profile(tmp_path, monkeypatch):
    proteins = {k: "MA" for k in "abcd"}
    guide = dict(child=dict(zip(proteins, "aacc")), eligible=["a", "c"])

    def fake(p, path, merge=None):
        if merge:
            return {"a": "M-A", "b": "MA-", "c": "MA-", "d": "MA-"}
        return p

    monkeypatch.setattr(protein_alignment, "_protein_msa", fake)
    report = {}
    short = dict(list(proteins.items())[:3])
    assert _guided_msa(short, tmp_path, guide, report) == short
    assert report["status"] == "too_few_intact_profiles"
    with pytest.raises(TwigError, match="internal alignment"):
        _guided_msa(proteins, tmp_path, guide, {})


def test_guides_require_exact_prepared_inventory(tmp_path):
    meta = dict(
        format="twig-families-calibrate-v1",
        members="membership",
        inputs=dict(baseline="input"),
        min_samples=2,
        hashes={},
    )
    prepare = dict(
        orthogroups=dict(orthogroups_sha256="membership"),
        family_inference_sha256="input",
    )
    (tmp_path / "prepare.json").write_text(json.dumps(prepare))
    groups = tmp_path / "alignment-groups.tsv"
    members = tmp_path / "alignment-members.tsv"
    groups.write_text(
        "family\tstatus\tinflation\tproteins\tchildren\teligible\tlargest\nOG1\tcandidate\t1.6\t4\t2\t4\t2\n"
    )
    members.write_text(
        "family\tprotein_id\tassembly\tinflation\tchild\teligible\n"
        + "".join(f"OG1\t{n}__x\t{n}\t1.6\t{c}__x\t1\n" for n, c in zip("ABCD", "AACC"))
    )
    for path in (groups, members):
        meta["hashes"][path.name] = digest_file(path)
    receipt = tmp_path / "results.json"
    receipt.write_text(json.dumps(meta))
    fasta = tmp_path / "cds.fa"
    fasta.write_text("".join(f">{n}__x\nATG\n" for n in "ABCD"))
    args = (tmp_path, tmp_path, {"OG1": (fasta,)})
    pin, guides = _load_guides(*args, {})
    assert guides["OG1"]["eligible"] == ["A__x", "C__x"]
    with pytest.raises(TwigError, match="inconsistent"):
        _load_guides(*args, {"assembly_map": {"B": "A"}})
    meta["inputs"]["prepared"] = digest_file(tmp_path / "prepare.json")
    receipt.write_text(json.dumps(meta, indent=2))
    with pytest.raises(TwigError, match="changed"):
        _load_guides(*args, {}, pin)
    (tmp_path / "prepare.json").write_text(json.dumps(prepare, indent=2))
    with pytest.raises(TwigError, match="annotation bundle"):
        _load_guides(*args, {})
    (tmp_path / "prepare.json").write_text(json.dumps(prepare))
    fasta.write_text(">A__x\nATG\n")
    with pytest.raises(TwigError, match="differ"):
        _load_guides(*args, {})
    members.write_text("")
    with pytest.raises(TwigError, match="checksum"):
        _load_guides(*args, {})
    meta["members"] = "other"
    receipt.write_text(json.dumps(meta))
    with pytest.raises(TwigError, match="inventory"):
        _load_guides(*args, {})


def test_native_stars_are_disjoint_and_respect_negative_links():
    from twig.seqlab.neighborhood_guides import _cores

    samples = dict(enumerate("ABCDCEFGH"))
    edges = [(0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (3, 5), (5, 6), (5, 7), (6, 7)]
    # Do not swallow another paralog by walking a path across families.
    cores = _cores(samples, edges, [(2, 3)])
    assert cores == [(0, [0, 1, 2]), (5, [3, 5, 6, 7])]
    assert _cores(samples, list(reversed(edges)), [(2, 3)]) == cores
    assert not _cores(samples, [(0, 2), (0, 4)], [])


def test_native_guide_replay_and_integrity(tmp_path):
    import gzip

    root = tmp_path / "neighborhoods"
    root.mkdir()
    fasta = tmp_path / "in.fa"
    names = [t + "__a" for t in "ABCDEFG"]
    fasta.write_text("".join(f">{k}\nATG\n" for k in names))
    with gzip.open(root / "loci.tsv.gz", "wt") as stream:
        stream.write("assembly\tfamily\tproteins\n")
        for name in names:
            stream.write(f"{name[0]}\tOG1,OG2\t{name},{name[0]}__b\n")
    for file, data in [
        ("conserved-pairs", [(1, 2), (1, 3), (4, 5), (4, 6)]),
        ("candidate-paralogs", [(1, 4)]),
    ]:
        with gzip.open(root / (file + ".tsv.gz"), "wt") as stream:
            stream.write("family\tleft_locus\tright_locus\n")
            for a, b in data:
                stream.write(f"OG1\t{a}\t{b}\n")
    meta = {
        "format": "twig-neighborhoods-v1",
        "hashes": {p.name: digest_file(p) for p in root.iterdir()},
    }
    (tmp_path / "prepare.json").write_text(json.dumps({"neighborhoods": meta}))
    panel = {"OG1": (fasta,)}
    pin, g = _load_guides(None, tmp_path, panel, {}, native=True)
    assert set(g["OG1"]["child"]) == set(names)
    assert g["OG1"]["child"]["G__a"] == ""
    assert g["OG1"]["eligible"] == ["locus-1", "locus-4"]
    assert _load_guides(root, tmp_path, panel, {}, pin) == (pin, g)
    assert not _load_guides(root, tmp_path, panel, {"assembly_map": {"B": "A"}}, pin)[1]
    (root / "loci.tsv.gz").write_bytes(b"bad")
    with pytest.raises(TwigError, match="checksum"):
        _load_guides(root, tmp_path, panel, {}, pin)
