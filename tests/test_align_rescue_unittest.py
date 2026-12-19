"""Exercise evidence, baseline ancestry and review gates for profile retries."""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from twig.cli.subcommands import get_parser_align_rescue
from twig.seqlab import align_rescue
from twig.seqlab.align_cds import _profile_records, _write_fasta_records
from twig.seqlab.align_post import filter_by_min_overlap
from twig.seqlab.align_roles import _digest
from twig.seqlab.orthogroup_cds import _sha256
from twig.seqlab.profile_agreement import _placement_map
from twig.utils import TwigError
from twig.utils.provenance import provenance_workflow


def _fixture(root: Path, *, baseline_full: bool = False):
    cds = {
        f"{assembly}__copy": "ATG" + codon * 34 + "TAA"
        for assembly, codon in zip("ABCDE", ["ACA", "AGC", "CAT", "CAA", "ACG"])
    }
    pre = _write_fasta_records(list(cds.items()), root / "pre.fa")
    original = _write_fasta_records(list(cds.items()), root / "source.fa")
    pre.with_suffix(".fa.trim_info").write_text(
        "seqName;initialSeqLength;nbKeep;nbTrim;nbInformativeTrim;percentHomologExcludingExtremities;percentHomologIncludingExtremities;keptSequences\n"
        + "".join(f"{n};{len(seq)};{len(seq)};0;0;1;1;true\n" for n, seq in cds.items())
    )
    parents = root / "parents.tsv"
    parents.write_text(
        "protein_id\tassembly\tcontig\tgene_id\n"
        + "".join(f"{n}\t{n[0]}\tctg\t{n}\n" for n in cds)
    )
    prefix = root / "baseline"
    final = prefix.with_suffix(".nt.fa")
    _write_fasta_records(
        [(n, seq[:-3]) for n, seq in cds.items() if n != "E__copy" or baseline_full],
        final,
    )
    archive = root / "baseline.provenance" / "run"
    archive.mkdir(parents=True)
    raw = _write_fasta_records(list(cds.items()), archive / "raw.fa")
    stored_final = archive / "final.fa"
    stored_final.write_bytes(final.read_bytes())
    roster = archive / "samples.tsv"
    roster.write_text("assembly\nA\nB\nC\nD\nE\n")
    rule = archive / "coverage.tsv"
    rule.write_text(
        "group\tmin_samples\tsamples\nbackground\t4\tA,B,C,D\nfocal\t1\tE\n"
    )
    artifacts = [
        {"role": role, "path": path.name, "sha256": _sha256(path)}
        for role, path in (
            ("input", raw),
            ("final_export", stored_final),
            ("min_samples_map", rule),
            ("coverage_samples", roster),
        )
    ]
    (archive / "manifest.json").write_text(
        json.dumps(
            dict(
                workflow="align_post",
                status="completed",
                parameters={
                    "min_samples_map": str(rule),
                    "samples": str(roster),
                    "min_pair_overlap": 23,
                },
                artifacts=artifacts,
            )
        )
    )
    evidence = root / "evidence.tsv"
    evidence.write_text(
        "sequence_id\tcds_sha256\tmodel_status\thomology_status\tevidence_reference\n"
        f"E__copy\t{_digest(cds['E__copy'])}\tintact\tsupported\tgenome-review\n"
    )
    args = get_parser_align_rescue().parse_args(
        [
            "-i",
            str(original),
            "--pre",
            str(pre),
            "--baseline",
            str(final),
            "--isoform-parent-map",
            str(parents),
            "--evidence",
            str(evidence),
            "--mafft",
            "/fixture/mafft",
            "-o",
            str(root / "trial"),
        ]
    )
    return args, raw


def _read_decision(args):
    return json.loads((args.outpath / "decision.json").read_text())


def test_passing_baseline_needs_no_backend(tmp_path):
    args, _ = _fixture(tmp_path, baseline_full=True)
    align_rescue.run_align_rescue(args)
    receipt = _read_decision(args)
    assert receipt["status"] == "keep_default"
    assert receipt["stages"] == {}


def test_coverage_loss_without_eligible_evidence_stays_on_hold(tmp_path):
    args, _ = _fixture(tmp_path)
    args.evidence.write_text(
        args.evidence.read_text().replace("intact\tsupported", "off_locus\tsupported")
    )
    align_rescue.run_align_rescue(args)
    receipt = _read_decision(args)
    assert receipt["status"] == "no_supported_retry"
    assert receipt["baseline_coverage"]["failed_groups"] == ["focal"]
    assert receipt["stages"] == {}
    assert "off_locus" in (args.outpath / "copies.tsv").read_text()


@pytest.mark.parametrize(
    "agreement,loss,status",
    [
        (35, False, "alternative_ready_for_review"),
        (27, False, "hold_alternative"),
        (35, True, "hold_alternative"),
    ],
)
def test_rescue_gate_on_original_raw_columns(
    tmp_path, monkeypatch, agreement, loss, status
):
    args, raw = _fixture(tmp_path)
    original = _profile_records(raw, aligned=True)
    before = {path: _sha256(path) for path in (raw, args.input, args.baseline)}
    calls = []

    @provenance_workflow
    def run_align_cds(parsed):
        core = _profile_records(parsed.backbone, aligned=True)
        add = _profile_records(parsed.input, aligned=False)
        assert core == {n: seq for n, seq in original.items() if n != "E__copy"}
        assert add == {"E__copy": original["E__copy"]}
        assert parsed.allow_backbone_insertions
        calls.append("profile")
        _write_fasta_records(list((core | add).items()), parsed.outpath)

    def independent(executable, out, backbone, expanded, positions, peptides):
        assert list(peptides) == ["E__copy"]
        masked = expanded["E__copy"][: agreement * 3] + "---" * (36 - agreement)
        return {"E__copy": masked}, {
            "E__copy": dict(
                macse_placed=35, mafft_placed=35, both_placed=35, agree=agreement
            )
        }

    @provenance_workflow
    def run_align_post(parsed):
        assert parsed.min_pair_overlap == 23
        adjusted = _profile_records(parsed.input, aligned=True)
        assert adjusted["E__copy"].endswith("---" * (36 - agreement))
        assert adjusted["A__copy"] == original["A__copy"]
        if loss:
            adjusted.pop("A__copy")
        calls.append("post")
        _write_fasta_records(
            list(adjusted.items()), parsed.out_prefix.with_suffix(".nt.fa")
        )

    monkeypatch.setattr(align_rescue, "run_align_cds", run_align_cds)
    monkeypatch.setattr(align_rescue, "run_align_post", run_align_post)
    monkeypatch.setattr(align_rescue, "_concordant_profiles", independent)
    align_rescue.run_align_rescue(args)
    receipt = _read_decision(args)
    assert calls == ["profile", "post"]
    assert receipt["status"] == status
    assert receipt["nominations"] == ["E__copy"]
    assert receipt["retained_additions"] == ["E__copy"]
    assert receipt["lost_baseline_copies"] == (["A__copy"] if loss else [])
    assert before == {path: _sha256(path) for path in before}
    with (args.outpath / "copies.tsv").open(newline="") as stream:
        assert (
            next(
                row
                for row in csv.DictReader(stream, delimiter="\t")
                if row["sequence_id"] == "E__copy"
            )["trial_retained"]
            == "True"
        )


def test_changed_baseline_is_rejected(tmp_path):
    args, _ = _fixture(tmp_path)
    args.baseline.write_text(args.baseline.read_text() + "\n")
    with pytest.raises(TwigError, match="matching the final FASTA checksum"):
        align_rescue.run_align_rescue(args)


def test_pretrimmed_cds_must_match_archived_raw_backbone(tmp_path):
    args, _ = _fixture(tmp_path)
    args.pre.write_text(args.pre.read_text().replace("ATGACA", "ATGAAA", 1))
    with pytest.raises(TwigError, match="do not match the archived raw backbone"):
        align_rescue.run_align_rescue(args)


def test_placement_map_validates_source_and_target_residues(tmp_path):
    path = tmp_path / "input.map"
    path.write_text(">q\n# elements\nA, 1, 1\nL, 2, -\nR, 3, 3\n")
    assert _placement_map(path, {"q": "ALR"}, {"q": "A-R"}) == {"q": {0: 0, 2: 2}}
    with pytest.raises(TwigError, match="Inconsistent MAFFT"):
        _placement_map(path, {"q": "ALR"}, {"q": "A-L"})


def _write_tied_rescue(out):
    from argparse import Namespace

    # Each candidate covers half the backbone. Their only failed pair has
    # equal overlap and length scores, so the real postfilter uses row order.
    backbone = {"A__core": "AAACCC", "B__core": "GGGTTT"}
    additions = {"E__copy": "AAA", "F__copy": "TTT"}
    expanded = backbone | {"E__copy": "AAA---", "F__copy": "---TTT"}
    decision = dict(
        admitted={name: {"role": "defer_low"} for name in additions},
        placement={},
        nominations=list(additions),
        status="hold_alternative",
        baseline="synthetic",
    )
    projected = align_rescue._project_trial(
        Namespace(mafft=None), out, backbone, expanded, additions, decision
    )
    path = _write_fasta_records(list(projected.items()), out / "trial.nt.fa")
    retained, _, _ = filter_by_min_overlap(path, 3, 3)
    final = _profile_records(retained, aligned=True)
    align_rescue._report(out, decision, backbone, backbone, additions, final, {})
    (out / "final.fa").write_bytes(retained.read_bytes())


def test_rescue_overlap_tie_across_hash_seeds(tmp_path):
    results = []
    for seed in ("1", "2", "3"):
        out = tmp_path / seed
        out.mkdir()
        # Python fixes string hashing at startup, so varying it requires fresh interpreters.
        subprocess.run(
            [
                sys.executable,
                "-c",
                "import runpy, sys; from pathlib import Path; "
                "runpy.run_path(sys.argv[1])['_write_tied_rescue'](Path(sys.argv[2]))",
                str(Path(__file__).resolve()),
                str(out),
            ],
            env={**os.environ, "PYTHONHASHSEED": seed},
            check=True,
        )
        results.append(
            ((out / "final.fa").read_bytes(), (out / "copies.tsv").read_bytes())
        )
        with (out / "copies.tsv").open() as source:
            flags = {
                row["sequence_id"]: row["trial_retained"]
                for row in csv.DictReader(source, delimiter="\t")
            }
        assert flags == {
            "A__core": "True",
            "B__core": "True",
            "E__copy": "False",
            "F__copy": "True",
        }
    assert results[0] == results[1] == results[2]
