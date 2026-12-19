"""Controls for independent assembly voting, frame preservation and the public trim CLI."""

import json
import random
from pathlib import Path

import pytest

from twig.cli.subcommands import get_parser_align_pre
from twig.locus.annotation import _translate, _unique_fasta
from twig.seqlab import align_pre, align_settings, homolog_blocks as hb
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def options(folder, *extra):
    return get_parser_align_pre().parse_args(
        [
            "-i",
            str(folder / "cds.fa"),
            "-o",
            str(folder / "pre.fa"),
            "--trim-method",
            "homolog-blocks",
            *map(str, extra),
        ]
    )


def family_peers(cigar):
    return {
        t: {(0, t + "_gene"): [(100.0, hb._blocks(1, 1, cigar, 6))]}
        for t in ["B", "C", "D"]
    }


def test_insertion_requires_independent_samples_and_conserved_flanks(tmp_path):
    args = options(tmp_path)
    peers = family_peers("35M20I40M")
    report = hb._classify("GCT" * 95, peers, {}, "A", args, 3)
    assert report["masked"] == [(105, 165)]
    assert report["supported_nt"] == 225
    assert report["retained"]
    repeat = {"B": {(0, k): [(100, [(0, 35, 0, 35), (55, 95, 35, 75)])] for k in "abc"}}
    assert not hb._classify("GCT" * 95, repeat, {}, "A", args, 1)["masked"]
    assert not hb._classify("GCT" * 95, peers, {}, "B", args, 3)["masked"]
    split_loci = {
        t: {
            (0, "left"): [(90, [(0, 35, 0, 35)])],
            (0, "right"): [(80, [(55, 95, 35, 75)])],
        }
        for t in peers
    }
    assert not hb._classify("GCT" * 95, split_loci, {}, "A", args, 3)["masked"]


def test_competing_exon_and_frameshift_protect_query(tmp_path):
    args = options(tmp_path)
    sequence = "TAA" + "GCT" * 94 + "A"
    peers = family_peers("35M20I40M")
    reference = {"LiuLiu": {(0, "exon_included"): [(500, [(0, 95, 0, 95)])]}}
    report = hb._classify(sequence, peers, reference, "A", args, 3)
    assert report["masked"] == []
    assert {"partial_terminal_codon", "internal_stop"} <= set(report["flags"])
    peers["C"][(1, "shifted")] = [(140, [(34, 56, 0, 22)])]
    report = hb._classify(sequence, peers, {}, "A", args, 3)
    assert report["masked"] == [] and "alternative_frame_hit" in report["flags"]
    assert not hb._classify(sequence, {}, {}, "A", args, 3)["retained"]
    assert hb._classify(sequence, {}, {}, "A", args, 2)["retained"]
    rare = hb._classify(sequence, {"B": peers["B"]}, {}, "A", args, 12)
    assert rare["retained"] and "lineage_restricted_homology" in rare["flags"]


def test_cli_and_profile_validation(tmp_path):
    assert (
        align_settings._read_settings(None)["align-pre"]["trim-method"]
        == "homolog-blocks"
    )
    assert (
        len(align_settings._grid(["align-pre.trim-method=macse,homolog-blocks"])) == 2
    )
    with pytest.raises(TwigError, match="Invalid value"):
        align_settings._grid(["align-pre.trim-method=invalid"])
    (tmp_path / "cds.fa").write_text(">missing_namespace\nATGCCC\n")
    with pytest.raises(TwigError, match="assembly-delim"):
        align_pre.run_align_pre(options(tmp_path))
    with pytest.raises(TwigError, match="conflicts"):
        align_pre.run_align_pre(options(tmp_path, "-A"))


@pytest.mark.skipif(not hb._DIAMOND.is_file(), reason="DIAMOND executable required")
def test_real_diamond_parent_selection_reference_and_source_crosswalk(
    tmp_path, monkeypatch
):
    # Identical across samples except for a known internal insertion in one isoform.
    rng = random.Random(164)
    codons = "GCT CGT AAC GAT TGT CAA GAA GGT CAT ATT CTG AAA ATG TTT CCT TCT ACT TGG TAT GTT".split()
    left, right = ("".join(rng.choices(codons, k=65)) for _ in range(2))
    insertion = "".join(rng.choices(codons, k=30))
    normal = left + right
    sequences = {
        "A__short": normal,
        "A__long": left + insertion + right,
        "A__paralog": normal,
        **{t + "__g": normal for t in "BCD"},
        "A__noise": "GCA" * 40,
    }
    source = tmp_path / "cds.fa"
    source.write_text("".join(f">{n}\n{s}\n" for n, s in sequences.items()))
    parents = tmp_path / "parents.tsv"
    parents.write_text(
        "protein_id\tassembly\tcontig\tgene_id\tparent_type\n"
        + "".join(
            f"{n}\t{n[0]}\t\t{'p' if n in ('A__short','A__long') else n}\tassembler\n"
            for n in sequences
        )
    )
    external = tmp_path / "ref.fa"
    external.write_text(">R1\n" + _translate(normal) + "\n")
    prepared = tmp_path / "prepared"
    prepared.mkdir()
    (prepared / "prepare.json").write_text(
        json.dumps(
            {
                "samples": {t: {} for t in "ABCD"},
                "source_kind": dict(
                    A="transcriptome", B="genome", C="genome", D="transcriptome"
                ),
                "external_reference": {
                    "assembly": "Ref",
                    "files": {
                        "pep": {"path": str(external), "sha256": digest_file(external)}
                    },
                },
            }
        )
    )
    monkeypatch.setattr(align_pre, "BIN_MACSE", "/no/macse/installed")
    args = options(tmp_path, "--prepared", prepared, "--isoform-parent-map", parents)
    align_pre.run_align_pre(args)
    doc = json.loads(Path(f"{args.outpath}.homolog-blocks.json").read_text())
    evidence = doc["sequences"]
    long = evidence["A__long"]
    assert (
        long["masked"]
        and abs(sum(b - a for a, b in long["masked"]) - len(insertion)) <= 6
    )
    assert (
        long["source_kind"] == "transcriptome"
        and evidence["B__g"]["source_kind"] == "genome"
    )
    assert long["reference_hits"][0][1] == "R1"
    result = dict(_unique_fasta(args.outpath))
    assert "A__paralog" in result and "A__noise" not in result
    assert "A__short" in result and "A__long" not in result
    assert all(
        "".join(sequences[n][a:b] for a, b in evidence[n]["retained_intervals"]) == v
        for n, v in result.items()
    )
    assert dict(_unique_fasta(source)) == sequences
    prefix = Path(f"{args.outpath}.provenance")
    manifest = json.loads(next(prefix.glob("*/manifest.json")).read_text())
    assert {
        "homolog_block_evidence",
        "family_hsps",
        "external_hsps",
        "trim_scores",
    } <= {a["role"] for a in manifest["artifacts"]}
    # The same alignment evidence routes a genome-backed insertion for
    # coordinate review, preserving every codon of its source annotation.
    prep_file = prepared / "prepare.json"
    receipt = json.loads(prep_file.read_text())
    receipt["samples"]["A"] = {"genome": {"path": "A.fa"}, "gff": {"path": "A.gff"}}
    receipt["source_kind"]["A"] = "genome"
    prep_file.write_text(json.dumps(receipt))
    args.outpath = tmp_path / "mixed.fa"
    align_pre.run_align_pre(args)
    mixed = json.loads(Path(f"{args.outpath}.homolog-blocks.json").read_text())[
        "sequences"
    ]["A__long"]
    assert mixed["masked"] == [] and mixed["genome_review_intervals"] == long["masked"]
    assert mixed["retained_intervals"] == [[0, len(sequences["A__long"])]]
    assert "check_own_genome_and_splice_junctions" in mixed["flags"]
    # The live reference cache must still verify the submitted proteome.
    external.write_text(">R1\nMISSING\n")
    args.force = True
    with pytest.raises(TwigError, match="checksum changed"):
        align_pre.run_align_pre(args)


def test_reversed_flanks_or_subject_deletion_cannot_mask(tmp_path):
    args = options(tmp_path)
    seq = "GCT" * 95
    for spans in (
        [(0, 35, 75, 110), (55, 95, 0, 40)],
        [(0, 35, 0, 35), (55, 95, 70, 110)],
    ):
        peers = {t: {(0, t): [(90, spans)]} for t in "BCD"}
        assert hb._classify(seq, peers, {}, "A", args, 3)["masked"] == []
    assert hb._blocks(1, 10, "12M3D18M", 6) == [(0, 12, 9, 21), (12, 30, 24, 42)]
    with pytest.raises(TwigError, match="CIGAR"):
        hb._blocks(1, 1, "2MXYZ3M", 6)


def test_lower_ranked_assembly_can_veto_a_private_exon_mask(tmp_path):
    seq = "GCT" * 95
    peers = {
        str(i): {(0, "main"): [(150, hb._blocks(1, 1, "35M20I40M", 6))]}
        for i in range(8)
    }
    peers["distant"] = {(0, "rare_exon"): [(80, [(35, 55, 15, 35)])]}
    report = hb._classify(seq, peers, {}, "A", options(tmp_path), 9)
    assert report["masked"] == []
    assert "distant" not in {hit[0] for hit in report["peers"]}
    assert ("distant", "rare_exon", 0, 105, 165) in report["mask_veto_hits"]


def test_nonstandard_code_and_input_output_collision(tmp_path):
    (tmp_path / "cds.fa").write_text(">A__x\nATGCCC\n")
    args = options(tmp_path, "--prepared", tmp_path)
    source = tmp_path / "samples.tsv"
    source.write_text("assembly\tgenetic_code\nA\t4\n")
    (tmp_path / "prepare.json").write_text(
        json.dumps(
            dict(
                sample_manifest=str(source),
                sample_manifest_sha256=digest_file(source),
                samples={"A": {}},
            )
        )
    )
    with pytest.raises(TwigError, match="genetic code 1"):
        align_pre.run_align_pre(args)
    args.outpath = args.input
    args.force = True
    with pytest.raises(TwigError, match="distinct paths"):
        align_pre.run_align_pre(args)
    assert args.input.read_text() == ">A__x\nATGCCC\n"


def test_prepared_panel_propagates_reference_only_to_experimental_method(
    tmp_path, monkeypatch
):
    from twig.seqlab import family_workflow

    prepared = tmp_path / "prepared"
    family = prepared / "orthogroups" / "OG1"
    family.mkdir(parents=True)
    (prepared / "prepare.json").write_text("{}")
    cds = family / "input.cds.fa"
    parents = family / "isoform-parents.tsv"
    observed = []

    def observe(operation, parser, argv, expected, prefix):
        args = parser().parse_args([str(value) for value in argv])
        observed.append(args)
        # An empty family terminates here for both calibration and production.
        return {"status": "rejected"}

    monkeypatch.setattr(family_workflow, "_run_stage", observe)
    for method in ("macse", "homolog-blocks"):
        dest = tmp_path / "run" / "twig-pre" / "OG1" / "pre.nt.fa"
        family_workflow._align_steps(
            cds,
            parents,
            dest,
            tmp_path / "aligned",
            tmp_path / "post",
            {},
            [],
            settings={"align-pre": {"trim-method": method}},
        )
    default, experimental = observed
    assert default.prepared is None and default.reference_cache is None
    assert experimental.prepared == prepared
    assert experimental.reference_cache == tmp_path / "run" / ".twig-reference-cache"
    assert default.input == experimental.input == cds
    assert default.isoform_parent_map == experimental.isoform_parent_map == parents


def test_same_sample_reference_cannot_rescue_or_select_a_no_hit_copy(tmp_path):
    seq = "GCT" * 95
    reference = {"A": {(0, "own_annotation"): [(100, [(0, 95, 0, 95)])]}}
    report = hb._classify(seq, {}, reference, "A", options(tmp_path), 3)
    assert not report["retained"]
    assert not report["reference_hits"] and report["reference_nt"] == 0
    assert report["masked"] == []


def test_review_distinguishes_retained_weak_intervals_from_excision(tmp_path):
    args = options(tmp_path)
    peers = {t: {(0, t): [(80, hb._blocks(21, 1, "30M20I30M", 6))]} for t in "BCD"}
    seq = "GCT" * 120
    # A matching reference exon keeps the internal block in the alignment.
    ref = {"R": {(0, "exon"): [(100, [(50, 70, 0, 20)])]}}
    result = hb._classify(seq, peers, ref, "A", args, 3)
    assert result["masked"] == []
    assert result["terminal_review_intervals"] == [(0, 60), (300, 360)]
    assert result["internal_review_intervals"] == [(150, 210)]
    assert "internal_below_peer_quorum" in result["flags"]
    masked = hb._classify(seq, peers, {}, "A", args, 3)
    assert masked["masked"] == [(150, 210)] and not masked["internal_review_intervals"]
