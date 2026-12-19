"""Exercise source conservatism and parent grouping in the alignment role export."""

import csv
import json
from hashlib import sha256

import pytest

from twig.cli.subcommands import get_parser_align_roles
from twig.seqlab.align_roles import run_align_roles
from twig.utils import TwigError


def _write(path, objects):
    path.write_text(
        "".join(f">{name}\n{sequence}\n" for name, sequence in objects.items())
    )
    return path


def _fixture(folder):
    source = dict(
        a="ATGAAATAA",
        b="ATGCAATAG",
        weak="ATGCCCTAA",
        alternate="ATGAAATAG",
        bad="ATGTGATAA",
        shuffled="ATGACATAA",
    )
    extra = dict(
        disrupted="ATGCAATAAA",
        off_site="ATGCAATAA",
        other1="ATGACGTAA",
        other2="ATGAAGTAA",
    )
    raw = _write(folder / "original.fa", source)
    pre = _write(
        folder / "pre.fa",
        {name: source[name] for name in ("a", "b", "bad", "shuffled")},
    )
    candidates = _write(folder / "candidates.fa", extra)
    scores = "seqName;initialSeqLength;nbKeep;nbTrim;nbInformativeTrim;percentHomologExcludingExtremities;percentHomologIncludingExtremities;keptSequences\n"
    for name, seq in source.items():
        scores += f"{name};{len(seq)};{len(seq)};0;0;1;1;true\n"
    (folder / "pre.fa.trim_info").write_text(scores)
    parents = folder / "parents.tsv"
    mappings = {name: name for name in source | extra}
    mappings.update(alternate="a", other2="other1")
    parents.write_text(
        "protein_id\tassembly\tcontig\tgene_id\n"
        + "".join(
            f"{name}\tAssembly\tc1\t{parent}\n" for name, parent in mappings.items()
        )
    )
    evidence = folder / "evidence.tsv"
    observed = [
        ("weak", "intact", "supported"),
        ("alternate", "intact", "supported"),
        ("disrupted", "disrupted", "supported"),
        ("off_site", "off_locus", "supported"),
        ("shuffled", "unreviewed", "rejected"),
        ("other1", "intact", "supported"),
        ("other2", "intact", "supported"),
    ]
    records = source | extra
    evidence.write_text(
        "sequence_id\tcds_sha256\tmodel_status\thomology_status\tevidence_reference\n"
        + "".join(
            f"{n}\t{sha256(records[n].encode()).hexdigest()}\t{m}\t{h}\treview\n"
            for n, m, h in observed
        )
    )
    args = get_parser_align_roles().parse_args(
        [
            "-i",
            str(raw),
            "--pre",
            str(pre),
            "--isoform-parent-map",
            str(parents),
            "--evidence",
            str(evidence),
            "--candidates",
            str(candidates),
            "-o",
            str(folder / "roles"),
        ]
    )
    return args


def test_role_table_separates_alignment_and_model_evidence(tmp_path):
    args = _fixture(tmp_path)
    run_align_roles(args)
    with (args.outpath / "roles.tsv").open() as handle:
        rows = {r["sequence_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    assert rows["weak"]["addition_eligible"] == "True"
    assert {n for n, row in rows.items() if row["role"] == "backbone"} == {"a", "b"}
    assert rows["alternate"]["role"] == "alternate_isoform"
    assert rows["disrupted"]["role"] == "defer_low"
    assert {n for n, row in rows.items() if row["role"] == "review"} == {
        "bad",
        "off_site",
        "shuffled",
    }
    assert rows["other1"]["reason"] == "multiple_supported_isoforms_require_review"
    assert rows["other2"]["addition_eligible"] == "False"
    assert (
        args.outpath / "additions.cds.fa"
    ).read_text() == ">weak\nATGCCCTAA\n>disrupted\nATGCAATAAA\n"
    assert (args.outpath / "less-reliable.regex").read_text() == "^disrupted$\n"
    summary = json.loads((args.outpath / "summary.json").read_text())
    assert summary["profile_ready"] and summary["less_reliable_additions"] == 1


def test_role_table_rejects_evidence_for_other_sequence_version(tmp_path):
    args = _fixture(tmp_path)
    args.candidates.write_text(
        args.candidates.read_text().replace("ATGCAATAAA", "ATGCGATAAA")
    )
    with pytest.raises(TwigError, match="invalid evidence for 'disrupted'"):
        run_align_roles(args)
    assert not args.outpath.exists()


def test_role_table_defers_intact_copy_after_a_targeted_coverage_failure(tmp_path):
    args = _fixture(tmp_path)
    lines = args.evidence.read_text().splitlines()
    lines[0] += "\tplacement_status"
    for i in range(1, len(lines)):
        lines[i] += "\t"
    digest = sha256(b"ATGCAATAG").hexdigest()
    lines.append(f"b\t{digest}\tintact\tsupported\treview\tdefer")
    args.evidence.write_text("\n".join(lines) + "\n")
    run_align_roles(args)
    with (args.outpath / "roles.tsv").open() as handle:
        rows = {r["sequence_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    assert rows["b"]["pre_retained"] == "True"
    assert rows["b"]["role"] == "defer_standard"
    assert rows["b"]["addition_eligible"] == "True"
    assert (args.outpath / "less-reliable.regex").read_text() == "^disrupted$\n"
