"""Review decisions must bind real FASTA contents, including negative outcomes."""

import csv
import json
from pathlib import Path

import pytest

from twig.cli.main import main
from twig.cli.main import setup_parsers
from twig.review.cli import get_parser_review
from twig.seqlab.align_review import run_align_review
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def table(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(header.split())
        writer.writerows(rows)
    return path


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def prepare(root):
    base = root / "base.fa"
    base.write_text(">A__1\nATGCCC\n")
    alt = root / "alternative.fa"
    alt.write_text(">A__1\nATGCCC\n>B__1\nATG---\n")
    sha = digest_file(alt)
    family = root / "rescue"
    family.mkdir()
    evidence = family / "decision.json"
    evidence.write_text(
        json.dumps(
            dict(
                baseline=str(base),
                baseline_sha256=digest_file(base),
                alternative=str(alt),
                alternative_sha256=sha,
                status="alternative_ready_for_review",
            )
        )
    )
    table(
        family / "copies.tsv",
        "sequence_id baseline_retained trial_retained model_status evidence_reference",
        [("A__1", True, True, "intact", "a"), ("B__1", False, True, "disrupted", "b")],
    )
    table(
        root / "families.tsv",
        "orthogroup coverage selected_alignment sha256",
        [
            ("OG1", "eligible", "base.fa", digest_file(base)),
            ("OG2", "eligible", "base.fa", digest_file(base)),
            ("OG3", "below_min_samples", "", ""),
        ],
    )
    table(
        root / "copies.tsv",
        "orthogroup protein_id baseline_status assembly",
        [
            ("OG1", "A__1", "retained", "A"),
            ("OG1", "B__1", "excluded", "B"),
            ("OG2", "A__1", "retained", "A"),
            ("OG3", "A__1", "retained", "A"),
        ],
    )
    reviews = table(
        root / "reviews.tsv",
        "orthogroup decision reason evidence alignment_sha256",
        [("OG1", "alternative", "Reviewed added copy", "rescue/decision.json", sha)],
    )
    return base, alt, reviews


def parse_apply(argv):
    parser = setup_parsers()
    get_parser_review(parser.add_subparsers())
    return parser.parse_args(["review", "apply", *argv])


def args(root, additional=()):
    return parse_apply(
        [
            "--align",
            str(root),
            "--reviews",
            str(root / "reviews.tsv"),
            "-o",
            str(root / "review"),
            *additional,
        ]
    )


def test_public_review_cli(tmp_path):
    base, alt, reviews = prepare(tmp_path)
    sha = digest_file(alt)
    assessment = table(
        tmp_path / "assessment.tsv",
        "orthogroup protein_id evidence_reference selection_eligibility alignment_sha256",
        [("OG1", "B__1", "manual codon inspection", "ineligible", sha)],
    )
    out = tmp_path / "review"
    assert (
        main(
            f"review apply --align {tmp_path} --reviews {reviews} --copy-evidence {assessment} -o {out}"
        )
        == 0
    )
    manifest = read(out / "gene-trees/input-manifest.tsv")
    assert [(r["orthogroup"], r["decision"]) for r in manifest] == [
        ("OG1", "alternative"),
        ("OG2", "baseline"),
    ]
    assert all(
        digest_file(out / r["alignment_from_project_root"]) == r["sha256"]
        for r in manifest
    )
    assert [r["sha256"] for r in manifest] == [sha, digest_file(base)]
    held = read(out / "families.tsv")[-1]
    assert held["decision"] == "hold" and held["reason"] == "below_min_samples"
    assessed = read(out / "copies.tsv")[1]
    assert (
        assessed["baseline_status"],
        assessed["tree_included"],
        assessed["disruption_status"],
        assessed["selection_eligibility"],
    ) == ("excluded", "True", "reported_disruption", "ineligible")
    assert json.loads((out / "review.json").read_text())[str(reviews)] == digest_file(
        reviews
    )
    assert (out / "reviews.tsv").read_bytes() == reviews.read_bytes()


def test_ready_alternative_can_be_held(tmp_path):
    _, _, reviews = prepare(tmp_path)
    table(
        reviews,
        "orthogroup decision reason evidence",
        [("OG1", "hold", "Await copy placement", "rescue/decision.json")],
    )
    out = run_align_review(args(tmp_path))
    r = read(out / "copies.tsv")[1]
    assert (
        r["candidate_included"],
        r["tree_included"],
        r["disruption_status"],
        r["selection_eligibility"],
    ) == ("True", "False", "reported_disruption", "unassessed")
    with pytest.raises(TwigError, match="new output"):
        run_align_review(args(tmp_path))


@pytest.mark.parametrize(
    "change, message",
    [
        ("stale", "SHA-256"),
        ("alternative_changed", "modified alignment"),
        ("wrong_roster", "retained copy IDs"),
        ("unknown_copy", "unknown protein"),
        ("stale_assessment", "incompatible"),
        ("missing_reason", "reason"),
        ("duplicate", "duplicate"),
        ("absent_eligible", "incompatible"),
        ("unknown_decision", "reason"),
    ],
)
def test_invalid_handoff_leaves_no_partial_result(tmp_path, change, message):
    base, alt, reviews = prepare(tmp_path)
    sha = digest_file(alt)
    extra = []
    if change == "stale":
        reviews.write_text(reviews.read_text().replace(sha, "0" * 64))
    elif change == "alternative_changed":
        alt.write_text(alt.read_text().replace("ATG---", "AAA---"))
    elif change == "wrong_roster":
        file = tmp_path / "copies.tsv"
        file.write_text(file.read_text().replace("B__1\texcluded", "B__1\tretained"))
    elif change == "duplicate":
        with reviews.open("a") as f:
            f.write(reviews.read_text().splitlines()[1] + "\n")
    elif change in {"missing_reason", "unknown_decision"}:
        reviews.write_text(
            reviews.read_text().replace(
                "Reviewed added copy"
                if change == "missing_reason"
                else "\talternative\t",
                "" if change == "missing_reason" else "\tpromote\t",
            )
        )
    else:
        if change == "absent_eligible":
            table(
                reviews,
                "orthogroup decision reason",
                [("OG1", "baseline", "Keep default")],
            )
        file = table(
            tmp_path / "assessment.tsv",
            "orthogroup protein_id evidence_reference selection_eligibility alignment_sha256",
            [
                (
                    "OG1",
                    "UNSEEN" if change == "unknown_copy" else "B__1",
                    "notes",
                    "eligible",
                    digest_file(base) if change == "absent_eligible" else "wrong",
                )
            ],
        )
        extra.extend(["--copy-evidence", str(file)])
    with pytest.raises(TwigError, match=message):
        run_align_review(args(tmp_path, extra))
    assert not (tmp_path / "review").exists()


@pytest.mark.parametrize("bad_binding", [False, True])
def test_legacy_revision_binds_full_headers_and_uses_fasta_tip_ids(
    tmp_path, monkeypatch, bad_binding
):
    from twig.seqlab import align_review

    root = tmp_path
    head = "A|target long description"
    records = {head: "ATGAAA", "B|other original header": "ATGCCC"}
    original = root / "original.fasta"
    original.write_text(">A|target\nATGAAA\n>B|other\nATGCCC\n")
    alternative = root / "alternative.fasta"
    alternative.write_text(">A|target\nATGTTT\n>B|other\nATGCCC\n")

    def snapshots(trial):
        if trial["trial_id"] == "trial":
            family = {**records, head: "ATGTTT"}
            if bad_binding:
                family["B|other original header"] = "AAATTT"
            return {"records": family}, alternative
        return {"records": records}, original

    monkeypatch.setattr(align_review, "_revision_snapshots", snapshots)
    trials = root / "trials.jsonl"
    points = [
        {
            "trial_id": "control",
            "case_id": "case",
            "proposal": {"kind": "original", "sequence": "ATGAAA"},
        },
        {
            "trial_id": "trial",
            "case_id": "case",
            "proposal": {"kind": "genomic_hypothesis", "sequence": "ATGTTT"},
            "decision": "needs_review",
        },
    ]
    trials.write_text("".join(json.dumps(r) + "\n" for r in points))
    (root / "inputs.jsonl").write_text(
        json.dumps(
            {
                "case": {
                    "case_id": "case",
                    "alignment_header": head,
                    "input_sha256": "test",
                },
                "record": {},
                "context": {"priority_interior_lesions": ["test"]},
            }
        )
        + "\n"
    )
    reviews = table(
        root / "reviews.tsv",
        "orthogroup decision reason evidence trial_id alignment_sha256",
        [
            (
                "OG1",
                "alternative",
                "Reviewed test trial",
                "trials.jsonl",
                "trial",
                digest_file(alternative),
            )
        ],
    )
    command = parse_apply(["--reviews", str(reviews), "-o", str(root / "review")])
    if bad_binding:
        with pytest.raises(TwigError, match="original family"):
            run_align_review(command)
        return
    output = run_align_review(command)
    row = read(output / "copies.tsv")[0]
    assert row["protein_id"] == "A|target" and row["candidate_included"] == "True"
    assert (
        row["tree_included"] == "True"
        and row["disruption_status"] == "candidate_disruption"
    )


def test_editable_exceptions_apply_candidate_and_preserve_automatic_family(tmp_path):
    base, alt, _ = prepare(tmp_path)
    shortlist = table(
        tmp_path / "candidates.tsv",
        "orthogroup evidence",
        [("OG1", "rescue/decision.json")],
    )
    issue = tmp_path / "worksheet"
    cli = f"--align {tmp_path}"
    assert main(f"review worksheet {cli} --candidates {shortlist} -o {issue}") == 0
    ledger = read(issue / "family-status.tsv")
    assert [(r["routing"], r["default_decision"]) for r in ledger] == [
        ("review", "baseline"),
        ("automatic", "baseline"),
        ("review", "hold"),
    ]
    worksheet = issue / "exceptions.tsv"
    rows = read(worksheet)
    assert [r["orthogroup"] for r in rows] == ["OG1", "OG3"]
    assert rows[0]["candidate_alignment_sha256"] == digest_file(alt)
    assert (
        main(f"review apply {cli} --worksheet {worksheet} -o {tmp_path}/unedited") == 0
    )
    assert [r["decision"] for r in read(tmp_path / "unedited/families.tsv")] == [
        "baseline",
        "baseline",
        "hold",
    ]
    rows[0].update(decision="alternative", reason="Accepted verified rescue")
    with worksheet.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(reversed(rows))
    assert (
        main(f"review apply {cli} --worksheet {worksheet} -o {tmp_path}/accepted") == 0
    )
    manifest = read(tmp_path / "accepted/gene-trees/input-manifest.tsv")
    assert [r["sha256"] for r in manifest] == [digest_file(alt), digest_file(base)]
    assert (tmp_path / "accepted/exceptions.tsv").read_bytes() == worksheet.read_bytes()
    assert all(
        Path(p).is_file()
        for p in json.loads((tmp_path / "accepted/review.json").read_text())
    )


@pytest.mark.parametrize(
    "error",
    [
        "missing_row",
        "duplicate",
        "pin",
        "decision_only",
        "absent_trial",
        "wrong_project",
    ],
)
def test_exception_errors_are_atomic(tmp_path, error):
    prepare(tmp_path)
    cli = f"--align {tmp_path}"
    work = tmp_path / "issue"
    assert main(f"review worksheet {cli} --flag-family OG2 -o {work}") == 0
    path = work / "exceptions.tsv"
    rows = read(path)
    fields = list(rows[0])
    if error == "missing_row":
        rows = rows[1:]
    elif error == "duplicate":
        rows.append(rows[0])
    elif error == "pin":
        rows[0]["baseline_alignment_sha256"] = "changed"
    elif error == "decision_only":
        rows[0]["decision"] = "hold"
    elif error == "absent_trial":
        rows[0].update(decision="alternative", reason="wishful")
    else:
        ledger = tmp_path / "families.tsv"
        ledger.write_text(ledger.read_text().replace("eligible", "changed", 1))
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    assert main(f"review apply {cli} --worksheet {path} -o {tmp_path}/bad") != 0
    assert not (tmp_path / "bad").exists()


def test_nominated_copy_works_without_reference_screen(tmp_path):
    base, _, _ = prepare(tmp_path)
    source = table(
        tmp_path / "nominated.tsv",
        "orthogroup protein_id retained_copy_status retained_copy_decision retained_copy_reason baseline_alignment_sha256 evidence_reference",
        [
            (
                "OG2",
                "A__1",
                "competing_paralog",
                "unresolved",
                "Separate annotated locus",
                digest_file(base),
                "placements.tsv",
            )
        ],
    )
    issue = tmp_path / "worksheet"
    cli = f"--align {tmp_path}"
    assert main(f"review worksheet {cli} --copy-evidence {source} -o {issue}") == 0
    copy = next(row for row in read(issue / "exceptions.tsv") if row["protein_id"])
    assert (copy["callable_bases"], copy["evidence_note"]) == (
        "6",
        "Separate annotated locus",
    )
    result = tmp_path / "replay"
    assert (
        main(f"review apply {cli} --worksheet {issue}/exceptions.tsv -o {result}") == 0
    )
    assessed = next(
        row for row in read(result / "copies.tsv") if row["orthogroup"] == "OG2"
    )
    assert (assessed["retained_copy_reason"], assessed["tree_included"]) == (
        "Separate annotated locus",
        "True",
    )
    source.write_text(
        source.read_text().replace("Separate annotated locus", "different")
    )
    assert (
        main(
            f"review apply {cli} --worksheet {issue}/exceptions.tsv -o {tmp_path}/stale"
        )
        != 0
    )
    assert not (tmp_path / "stale").exists()


def test_standard_screen_keeps_copies_and_preserves_independent_assessments(tmp_path):
    # All IDs share one naming prefix. Peer votes must use the explicit assembly map.
    records = {f"copy{i}": "GCT" * 60 for i in range(4)}
    records.update(short="TGT" * 6 + "GCT" * 14 + "---" * 40, sister="GCT" * 60)
    fa = tmp_path / "base.fa"
    fa.write_text("".join(f">{p}\n{s}\n" for p, s in records.items()))
    pin = digest_file(fa)
    table(
        tmp_path / "families.tsv",
        "orthogroup coverage selected_alignment sha256",
        [("OG1", "eligible", "base.fa", pin)],
    )
    table(
        tmp_path / "copies.tsv",
        "orthogroup protein_id assembly baseline_status",
        [
            ("OG1", p, p if p.startswith("copy") else "voucher", "retained")
            for p in records
        ],
    )
    args = f"--align {tmp_path}"
    out = tmp_path / "worksheet"
    assert main(f"review worksheet {args} -o {out}") == 0
    family, copy = read(out / "exceptions.tsv")
    assert family["proposed_action"] == "baseline"
    assert (copy["protein_id"], copy["proposed_action"], copy["trigger"]) == (
        "short",
        "keep",
        "alignment_only_nomination",
    )
    assert "Codons 1–20: 6/20" in copy["evidence_note"]
    assert "20/60" in copy["evidence_note"]
    assert (
        main(
            f"review apply {args} --worksheet {out}/exceptions.tsv -o {tmp_path}/apply"
        )
        == 0
    )
    assert read(tmp_path / "apply/families.tsv")[0]["sha256"] == pin
    assert all(
        r["tree_included"] == "True" and r["selection_eligibility"] == "unassessed"
        for r in read(tmp_path / "apply/copies.tsv")
    )
    manual = table(
        tmp_path / "prior.tsv",
        "orthogroup protein_id retained_copy_status retained_copy_decision retained_copy_reason baseline_alignment_sha256 evidence_reference",
        [
            (
                "OG1",
                "short",
                "prior_review",
                "sensitivity_only",
                "Independent observation",
                pin,
                "journal",
            )
        ],
    )
    assert (
        main(f"review worksheet {args} --copy-evidence {manual} -o {tmp_path}/both")
        == 0
    )
    family, copy = read(tmp_path / "both/exceptions.tsv")
    assert copy["proposed_action"] == "sensitivity_only"
    assert (
        "Independent observation" in copy["evidence_note"]
        and "20/60" in copy["evidence_note"]
    )
    assert set(copy["trigger"].split(";")) == {
        "prior_review",
        "alignment_only_nomination",
    }


def test_alignment_screen_unassessed_codons_and_assembly_support():
    from twig.seqlab.worksheet_screen import _alignment_nominations

    records = {f"paralog{i}": "GCT" * 20 for i in range(8)}
    records.update(
        alternative="TGT" * 20,
        marked="TAANNNGCT" + "---" * 17,
        terminal="GCT" * 18 + "TAGNNN",
    )
    roster = {p: "one_assembly" for p in records}
    roster.update(alternative="other", marked="third", terminal="fourth")
    # Copies from a single assembly cannot establish a conserved window. A terminal
    # stop followed by masking is uninformative, while a stop before callable CDS is flagged.
    assert _alignment_nominations(records, roster) == {
        "marked": "Internal stop codon(s) at 1"
    }


def test_trinity_corset_flags_bind_retained_isoforms_and_keep_membership(tmp_path):
    # Include another voucher, independent genes, an unretained isoform and two
    # ORFs on the same transcript. Only cross-parent, within-gene isoforms qualify.
    from twig.seqlab.protein_identity import _encode

    def tip(sample, gene, isoform, orf=1):
        return f"{sample}__{_encode(f'TRINITY_DN4_c1_g{gene}_i{isoform}.p{orf}')}"

    a, b = tip("A", 1, 1), tip("A", 1, 2)
    raw = "TRINITY_DN4_c1_g1_i3.p1"
    annotations = [
        (a, "A", "", "Cluster-1.0", "assembler"),
        (b, "A", "", "Cluster-2.0", "assembler"),
        (raw, "A", "", "Cluster-1.0", "assembler"),
        (tip("B", 1, 2), "B", "", "Cluster-5.0", "assembler"),
        (tip("A", 2, 1), "A", "", "Cluster-5", "assembler"),
        (tip("A", 2, 1, 2), "A", "", "Cluster-6", "assembler"),
        (tip("A", 3, 1), "A", "chr1", "Cluster-7", "gff"),
        (tip("A", 3, 2), "A", "chr1", "Cluster-8", "gff"),
        (tip("A", 1, 4), "A", "", "Cluster-3.0", "assembler"),
    ]
    seqs = tmp_path / "final.fa"
    seqs.write_text("".join(f">{row[0]}\nGCTGCT\n" for row in annotations[:-1]))
    sha = digest_file(seqs)
    table(
        tmp_path / "families.tsv",
        "orthogroup coverage selected_alignment sha256",
        [("OG1", "eligible", seqs.name, sha)],
    )
    table(
        tmp_path / "copies.tsv",
        "orthogroup protein_id assembly baseline_status",
        [
            (
                "OG1",
                row[0],
                row[1],
                "excluded" if row == annotations[-1] else "retained",
            )
            for row in annotations
        ],
    )
    archive = tmp_path / "twig-pre/OG1/pre.nt.fa.provenance/run"
    archive.mkdir(parents=True)
    parent = table(
        archive / "0009-parents.tsv",
        "protein_id assembly contig gene_id parent_type",
        annotations,
    )
    receipt = tmp_path / "twig-post/OG1/family.json"
    receipt.parent.mkdir(parents=True)
    receipt.write_text(
        json.dumps(
            dict(
                inputs=dict(parent_sha256=digest_file(parent)),
                files={str(parent.relative_to(tmp_path)): digest_file(parent)},
            )
        )
    )
    out = tmp_path / "worksheet"
    assert main(f"review worksheet --align {tmp_path} -o {out}") == 0
    family, *rows = read(out / "exceptions.tsv")
    assert family["trigger"] == "trinity_corset_disagreement"
    assert {r["protein_id"] for r in rows} == {a, b, raw}
    assert all(
        r["proposed_action"] == "keep" and r["evidence"] == str(parent) for r in rows
    )
    b_note = next(r["evidence_note"] for r in rows if r["protein_id"] == b)
    assert "i1 (Cluster-1.0)" in b_note and "i3 (Cluster-1.0)" in b_note
    apply = f"review apply --align {tmp_path} --worksheet {out}/exceptions.tsv"
    assert main(f"{apply} -o {tmp_path}/export") == 0
    assert read(tmp_path / "export/families.tsv")[0]["sha256"] == sha
    parent.write_text(parent.read_text().replace("Cluster-2.0", "Cluster-9.0"))
    assert main(f"{apply} -o {tmp_path}/stale") != 0
    assert not (tmp_path / "stale").exists()
