"""Exercise post-selection adjudication against a fixed ortholog core."""

import json
import random
import shutil
from argparse import Namespace
from hashlib import sha256
from itertools import product
from pathlib import Path

import pytest

from twig.cli.subcommands import get_parser_align_post, get_parser_align_pre
from twig.locus.annotation import _translate, _unique_fasta
from twig.seqlab import align_cds, align_post
from twig.seqlab.core_alignment import (
    _merge_placements,
    _scoring_protein,
    _screen_additions,
)
from twig.seqlab.core_frames import _enrich_frames, _peer_blocks, _review_frame
from twig.seqlab.homolog_blocks import _classify, trim_homolog_blocks
from twig.seqlab.protein_alignment import _align_experimental
from twig.utils import TwigError


def _example():
    # A short, strong alternate match competes with much longer expected hits.
    peers = {s: {(0, s + "__1"): [(900, [(0, 60, 0, 60)])]} for s in "BCD"}
    peers["B"][1, "B__2"] = [(80, [(9, 24, 0, 15)])]
    opts = get_parser_align_pre().parse_args(["-i", "input", "-o", "output"])
    row = _classify("GCT" * 60, peers, {}, "A", opts, 3)
    row["peer_blocks"] = _peer_blocks(row, peers)
    row["retained_intervals"] = [[0, 180]]
    selected = {s + "__1": [[0, 180]] for s in "ABCD"}
    return row, selected


def test_discarded_target_needs_independent_expected_support():
    row, selected = _example()

    def route(aliases=None):
        return _review_frame("A__1", row, selected, {"assembly_map": aliases or {}}, 3)[
            "route"
        ]

    assert route() == "original_frame"
    assert route({"D": "C"}) == "macse"
    assert route({"D": "A"}) == "macse"
    row["projected_support"] = [["B", 0, 180], ["A", 0, 180]]
    assert route({"D": "C"}) == "macse"
    row["projected_support"].append(["anchor", 0, 180])
    assert route({"D": "C"}) == "original_frame"
    row["projected_support"].append(["another", 0, 180])
    assert route({"D": "C", "B": "C"}) == "macse"
    selected["B__2"] = [[0, 45]]
    assert route() == "macse"
    del row["peer_blocks"]
    assert route() == "macse"


def test_local_intervals_and_trimmed_subject():
    row, selected = _example()
    # A deletion in the target overlaps part of the original disputed interval.
    selected["C__1"] = [[0, 36], [42, 180]]
    assert _review_frame("A__1", row, selected, {}, 3)["route"] == "macse"
    row["retained_intervals"] = [[0, 36], [42, 180]]
    review = _review_frame("A__1", row, selected, {}, 3)
    assert review["route"] == "original_frame"
    assert [v["trimmed_nt"] for v in review["intervals"]] == [[28, 36], [36, 67]]
    row["retained_intervals"] = [[0, 27], [75, 180]]
    assert _review_frame("A__1", row, selected, {}, 3)["reason"] == "trimmed_away"


def _cds():
    rng = random.Random(915)
    codons = [
        "".join(x)
        for x in product("ACGT", repeat=3)
        if "".join(x) not in {"TGA", "TAA", "TAG"}
    ]
    # Preserve a stop-free ORF between compensating indels. An internal-stop
    # screen alone cannot recognize this kind of synthetic frame disruption.
    while True:
        seq = "ATG" + "".join(rng.choices(codons, k=145))
        changed = seq[:123] + "G" + seq[123:302] + seq[303:]
        if "*" not in _translate(changed):
            return seq, changed


@pytest.mark.skipif(not shutil.which("diamond"), reason="requires DIAMOND")
def test_saved_blocks_track_the_scored_targets(tmp_path):
    seq, changed = _cds()
    records = {k + "__1": seq for k in "ABCD"} | {"E__1": changed}
    args = get_parser_align_pre().parse_args(
        [
            "-i",
            str(tmp_path / "in.fa"),
            "-o",
            str(tmp_path / "pre.fa"),
            "--trim-method",
            "homolog-blocks",
        ]
    )
    args.input.write_text("".join(f">{k}\n{s}\n" for k, s in records.items()))
    args.locus_evidence = tmp_path / "locus.json"
    args.locus_evidence.write_text(
        json.dumps(
            dict(
                core_first={"method": "core-first"},
                records={
                    n: dict(placements={}, support="anchors", flags=[]) for n in records
                },
            )
        )
    )
    trim_homolog_blocks(args.input, args)
    rows = json.loads(Path(f"{args.outpath}.homolog-blocks.json").read_text())[
        "sequences"
    ]
    row = rows["E__1"]
    assert "alternative_frame_hit" in row["flags"]
    selected = {n: r["retained_intervals"] for n, r in rows.items()}
    call = _review_frame("E__1", row, selected, {}, 3)
    assert call["route"] == "macse"
    assert len(call["intervals"][0]["shifted_representatives"]) == 4


def test_padding_and_declined_placement(tmp_path, monkeypatch):
    def profile(args, path, insertions, project, *, stage_snapshot):
        assert insertions and not project and not stage_snapshot
        args.outpath.write_text(">copy0\nATG---GCTGCT\n>copy1\n!ATGCTGCT!!A\n")

    monkeypatch.setattr(align_cds, "_align_to_backbone", profile)
    review = {"X": {}, "Y": {}}
    placed, rejected = _enrich_frames(
        Namespace(),
        {"A": "ATGGCTGCT"},
        {"X": "ATGCTGCTA", "Y": "ATGGCTGCT"},
        tmp_path,
        review,
    )
    assert placed == {"A": "ATG---GCTGCT", "X": "!ATGCTGCT!!A"}
    assert rejected == {"Y": "macse_not_placed"}
    assert review["X"]["macse"] == "terminal_padding"


def test_moved_core_refuses_enrichment_but_backend_error_propagates(
    tmp_path, monkeypatch
):
    core = {"A": "ATGGCT"}
    additions = {"X": "ATGGCT", "Y": "ATGTTT"}
    review = {name: {} for name in additions}

    def fail(*args, **kwargs):
        raise failure

    monkeypatch.setattr(align_cds, "_align_to_backbone", fail)
    failure = align_cds._BackboneChanged("changed core")
    placed, rejected = _enrich_frames(Namespace(), core, additions, tmp_path, review)
    assert placed == core
    assert rejected == dict.fromkeys(additions, "macse_changed_core")
    assert all(row["macse"] == "changed_core" for row in review.values())
    failure = align_cds._EnrichmentFailed("backend failed")
    with pytest.raises(align_cds._EnrichmentFailed, match="backend failed"):
        _enrich_frames(Namespace(), core, additions, tmp_path, review)


def test_independent_insertions_and_terminal_stop():
    # Both aligners insert at the same boundary. A column used only by a
    # rejected query has become empty in the MACSE panel.
    core = {"A": "ATGGCT", "B": "ATG---"}
    ordinary = {"A": "ATG---GCT---", "B": "ATG---------", "C": "ATGAAAGCTTAA"}
    enriched = {"A": "ATG------GCT", "B": "ATG---------", "D": "ATGC!!---GCT"}
    assert _merge_placements(core, ordinary, enriched) == {
        "A": "ATG------GCT---",
        "B": "ATG------------",
        "C": "ATGAAA---GCTTAA",
        "D": "ATG---C!!GCT---",
    }
    moved = dict(enriched, B="---ATG------")
    with pytest.raises(TwigError, match="changed a fixed core codon"):
        _merge_placements(core, ordinary, moved)


@pytest.mark.parametrize("method", ["macse", "addfragments"])
def test_fixed_core_scoring_excludes_other_additions_and_masked_codons(method):
    samples = {n + "__1": n for n in "ABC"}
    settings = {"backbone-min-sites": 2, "backbone-min-samples": 3}
    guide = {"overlap": 0.5, "identity": 0.4, "assembly_map": {"alias": "A"}}
    expanded = dict.fromkeys(samples, "MAAAAA--")
    expanded.update(
        {
            "alias__2": "MAAAAA--",
            "short": "MA------",
            "mismatch": "MGGGGG--",
            "matched": "MAA-----",
        }
    )
    if method == "macse":
        # Two triplet gaps, two partials, one internal stop, a terminal
        # stop and two matches. Only the two callable residues can vote.
        expanded["masked"] = _scoring_protein("ATG!ATGCTTAAG!!---TAG---")
        assert expanded["masked"] == "MXAXX---"
    decisions = {}
    keep = _screen_additions(expanded, samples, guide, settings, method, decisions)
    assert keep == {*samples, "matched"}
    assert decisions["matched"]["placed_by"] == method
    assert decisions["alias__2"]["shared"] == 0
    assert decisions["short"]["reason"] == "low_overlap"
    assert decisions["mismatch"]["reason"] == "low_identity"
    if method == "macse":
        check = decisions["masked"]
        assert check["reason"] == "low_overlap"
        assert check["shared"] == check["matches"] == 2
        assert check["query_sites"] == 5
        assert check["identity"] == 1.0


@pytest.mark.skipif(
    not all(shutil.which(n) for n in ("macse", "mafft")),
    reason="requires MACSE and MAFFT",
)
def test_core_reassessment_real_alignment(tmp_path):
    intact, broken = _cds()
    records = {s + "__1": intact for s in "ABCDH"} | {
        "I__1": broken,
        "J__1": intact,
        "K__1": intact,
    }
    # Use the real panel for the discarded isoform and require the codon-aware
    # route for a surviving target, with both intact and disrupted additions.
    rows = {}
    for n, seq in records.items():
        row, _ = _example()
        row["retained_intervals"] = [[0, len(seq)]]
        row["trimmed_cds_sha256"] = sha256(seq.encode()).hexdigest()
        if n[0] in "BCD":
            row["flags"] = []
        if n[0] in "IJ":
            row["peers"] = [[s, s + "__1", 1, 130] for s in "BCD"]
            row["peer_blocks"] = [[[124, 301, 123, 300]] for _ in "BCD"]
            row["alternate_frame"] = [[124, 301]]
        rows[n] = row
    args = Namespace(
        input=tmp_path / "in.fa",
        outpath=tmp_path / "out.fa",
        engine="hybrid",
        max_refine_iter=-1,
        seq_lr=["K__1"],
        pre_evidence=tmp_path / "evidence.json",
    )
    args.input.write_text("".join(f">{n}\n{s}\n" for n, s in records.items()))
    args.pre_evidence.write_text(
        json.dumps(dict(method="homolog-blocks", sequences=rows))
    )
    guide = dict(
        method="core-first",
        core=sorted(records.keys() - {"H__1"}),
        assembly_map={},
        hold=["H"],
        overlap=0.5,
        identity=0.4,
    )
    _align_experimental(args, guide=guide)
    report = json.loads(Path(str(args.outpath) + ".engine.json").read_text())
    p = report["placements"]
    assert p["A__1"]["placed_by"] == "backbone"
    assert "alternative_frame_hit" in report["flags"]["A__1"]
    assert p["H__1"]["placed_by"] == "addfragments"
    assert p["K__1"]["reason"] == "uncertain_coding_frame"
    assert p["J__1"]["frame_review"]["macse"] == "no_marker"
    assert p["J__1"]["placed_by"] == "macse"
    shifted = p["I__1"]
    assert shifted["placed_by"] == "macse" and shifted["reason"] is None
    assert shifted["frame_review"]["macse"] == "internal_partial_codon"
    output = dict(_unique_fasta(args.outpath))
    assert output.keys() == records.keys() - {"K__1"}
    assert all(
        row.replace("-", "").replace("!", "") == records[name]
        for name, row in output.items()
    )
    assert all(output[name] == output["A__1"] for name in output if name != "I__1")
    raw = output["I__1"]
    codons = [raw[i : i + 3] for i in range(0, len(raw), 3)]
    masked = [i for i, c in enumerate(codons, 1) if "!" in c]
    assert masked and masked == shifted["frame_review"]["partial_codons_1based"]
    assert shifted["shared"] == shifted["query_sites"] - len(masked)
    assert shifted["overlap"] == shifted["shared"] / max(
        shifted["query_sites"], shifted["core_sites"]
    )
    assert shifted["identity"] > 0.95

    # Verify the real post-filter keeps both flanks and masks each affected
    # codon without changing the raw alignment used for review.
    prefix = tmp_path / "filtered"
    post = get_parser_align_post().parse_args(
        ["-i", str(args.outpath), "-o", str(prefix), "--skip-trimal"]
    )
    align_post.run_align_post(post)
    filtered = dict(_unique_fasta(prefix.with_suffix(".nt.fa")))
    assert filtered["I__1"] == "".join("NNN" if "!" in c else c for c in codons)
    if shutil.which("trimal"):
        prefix = tmp_path / "trimmed"
        post = get_parser_align_post().parse_args(
            ["-i", str(args.outpath), "-o", str(prefix)]
        )
        align_post.run_align_post(post)
        trimmed = dict(_unique_fasta(prefix.with_suffix(".nt.fa")))
        # trimAl can discard the insertion column. At the deletion the
        # masked query codon sits opposite conserved, fully called core bases.
        assert trimmed["A__1"] == intact
        assert trimmed["I__1"] == "".join(
            "NNN" if "!" in c else c
            for i, c in enumerate(codons)
            if output["A__1"][3 * i : 3 * i + 3] != "---"
        )
    assert dict(_unique_fasta(args.outpath)) == output
