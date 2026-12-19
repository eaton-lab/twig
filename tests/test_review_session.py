"""Session decisions and previews must keep evidence, roots, columns and scopes distinct."""

import csv
import json
from argparse import Namespace
from concurrent.futures import ThreadPoolExecutor

import pytest

from twig.review.evidence import _tree
from twig.review.session import _export, _history, _import, _load, _open, _save, _writer
from twig.review.trees import _conflicts, _preview, _screen
from twig.seqlab.review_exceptions import _run_exceptions
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _args(tmp):
    args = Namespace(
        session=tmp / "session",
        align=tmp / "align",
        worksheet=tmp / "worksheet" / "exceptions.tsv",
        placements=None,
        trees=None,
        roots=None,
        species_tree=None,
        outgroup="A",
        genetic_code=1,
        min_ufboot=95,
    )
    args.align.mkdir()
    source = args.align / "base.fa"
    source.write_text(
        ">A1 alpha\nacgTAA\n>A2\nATG---\n>B1\nTTTCCC\n>C1\nATGGGG\n>D1\nATGCCC\n"
    )
    sha = digest_file(source)
    (args.align / "families.tsv").write_text(
        f"orthogroup\tcoverage\tselected_alignment\tsha256\nOG\teligible\tbase.fa\t{sha}\n"
    )
    (args.align / "copies.tsv").write_text(
        "orthogroup\tprotein_id\tbaseline_status\tassembly\n"
        + "".join(
            f"OG\t{p}\tretained\t{p[0]}\n" for p in ("A1", "A2", "B1", "C1", "D1")
        )
    )
    (args.align / "run.json").write_text(
        json.dumps(
            {
                "signature": {
                    "coverage": {
                        "coverage_groups": {
                            "focal": {"samples": ["A"], "min_samples": 1},
                            "others": {"samples": ["B", "C", "D"], "min_samples": 2},
                        }
                    }
                }
            }
        )
    )
    _run_exceptions(
        Namespace(
            align=args.align,
            output=args.worksheet.parent,
            write_exceptions=True,
            copy_evidence=None,
            candidates=None,
            flag_family=None,
            retained_copy_review=None,
            exceptions=None,
        )
    )
    return args


def test_scopes_replay_and_stale_evidence(tmp_path):
    args = _args(tmp_path)
    with _writer(args.session):
        data, ver = _open(args)
        with pytest.raises(TwigError, match="Another reviewer"), _writer(args.session):
            pass
    db = args.session / "session.sqlite"

    def event(scope, target, value):
        return dict(
            family="OG",
            scope=scope,
            target=target,
            value=value,
            reason="reviewed original alignment",
        )

    def save(rev, events):
        return _save(db, data, ver, "reviewer A", rev, ver, events)

    assert (
        save(
            0,
            [
                event(
                    "lineage",
                    "ortholog",
                    {"members": ["A1", "B1", "C1", "D1"], "root": "A1"},
                )
            ],
        )
        == 1
    )
    for value in (
        {"members": ["A1", "A2"], "root": "A1"},
        {"members": ["B1", "C1"], "root": "B1"},
    ):
        with pytest.raises(TwigError):
            save(1, [event("full", "A2", "exclude"), event("lineage", "bad", value)])
    # The entire batch must roll back if the final decision is invalid.
    assert len(_history(db)) == 1
    with pytest.raises(TwigError, match="Stale revision"):
        save(0, [event("full", "A1", "include")])
    assert (
        save(
            1,
            [
                event("selection", "B1", "eligible"),
                event("full", "A1", "exclude"),
                event("full", "A2", "exclude"),
            ],
        )
        == 4
    )

    def out(name, revision):
        return _export(
            Namespace(session=args.session, output=tmp_path / name, revision=revision)
        )

    base = out("untouched", 0)
    path = "gene-trees/alignments/OG.nt.fa"
    assert (base / "full" / path).read_bytes() == (args.align / "base.fa").read_bytes()
    current = out("review", None)
    assert (
        (current / "lineages/ortholog" / path)
        .read_text()
        .startswith(">A1 alpha\nacgTAA\n")
    )
    assert _rows(current / "full/coverage.tsv")[0]["failed"] == '["focal"]'
    assert _rows(current / "full/gene-trees/input-manifest.tsv") == []
    assert (current / "selection" / path).read_text() == ">B1\nTTTCCC\n"
    replay = out("replay", 4)
    assert (replay / "export.json").read_bytes() == (
        current / "export.json"
    ).read_bytes()
    # A fresh reviewer may reapply batch choices, with their own attribution.
    with _writer(args.session):
        assert (
            _import(
                Namespace(
                    session=args.session,
                    input=current / "decisions.tsv",
                    reviewer="reviewer B",
                    revision=4,
                )
            )
            == 8
        )
    assert _history(db)[-1]["reviewer"] == "reviewer B"
    (args.align / "base.fa").write_text(">stale\nATG\n")
    with pytest.raises(TwigError):
        _load(db)
    with pytest.raises(TwigError):
        save(8, [event("full", "A1", "include")])
    with pytest.raises(TwigError):
        out("stale", 8)


def test_racing_edits(tmp_path):
    args = _args(tmp_path)
    with _writer(args.session):
        data, ver = _open(args)

    def save(i):
        try:
            return _save(
                args.session / "session.sqlite",
                data,
                ver,
                str(i),
                0,
                ver,
                [
                    dict(
                        family="OG",
                        scope="full",
                        target="B1",
                        value="include",
                        reason="checked",
                    )
                ],
            )
        except TwigError:
            return 0

    with ThreadPoolExecutor(2) as pool:
        assert sorted(pool.map(save, range(2))) == [0, 1]


def test_projected_discordance_and_pruned_preview(tmp_path):
    gene = _tree("((A1:1,B:2)99/100:1,(A2:3,C:2)0/88:1,D:2);")
    species = _tree("((A,B),C,D);")
    roster = {p: p[0] for p in gene.get_tip_labels()}
    boot = tmp_path / "boot"
    boot.write_text("((A1,B),(A2,C),D);\n" * 3)
    s = _screen(gene, species, roster, boot, {p: p for p in roster}, 95)
    assert s["flags"] == ["A2"] and s["replicates"] == 3
    assert not _conflicts(1, 2, 15)
    assert {
        n["label"]
        for n in _preview(gene, ["A1", "B", "C", "D"], "A1")
        if not n["children"]
    } == {"A1", "B", "C", "D"}
    assert "0/88" in {n.name for n in gene}
    assert not _screen(
        gene, _tree("(A,B,C,D);"), roster, boot, {p: p for p in roster}, 95
    )["flags"]


def test_bounded_comparisons_and_missing_outgroup(tmp_path):
    # A multifurcation gives one candidate lineage with 128 combinations.
    samples = list("ABCDEFG")
    tips = [s + c for s in samples for c in "12"]
    text = "(" + ",".join(tips) + ");"
    tree = _tree(text)
    bootstrap = tmp_path / "replicates"
    bootstrap.write_text(text + "\n")
    result = _screen(
        tree,
        _tree("(" + ",".join(samples) + ");"),
        {p: p[0] for p in tips},
        bootstrap,
        {p: p for p in tips},
        95,
    )
    (lineage,) = result["lineages"]
    assert lineage["incomplete"] and lineage["total"] == 128
    assert (
        len(lineage["trials"])
        == len({tuple(row["picks"]) for row in lineage["trials"]})
        == 64
    )
    nodes = _preview(tree, ["B1", "C1", "D1", "E1"], None)
    assert len(nodes[-1]["children"]) >= 3


def test_family_overview_counts_and_missing_tree_evidence():
    from twig.review.overview import _overview

    family = dict(family={"selected_source": "source.fa"}, tree=None, exceptions=[])
    assert _overview(family, True) == dict(
        issues=[],
        flagged_ids=[],
        tree_status="No gene tree supplied",
        reference_loci=dict(placed_copies=0, placed_vouchers=0, recurrent=[], flags={}),
    )
    family["exceptions"] = [
        dict(trigger="overlapping_reference_span", protein_id=p) for p in ("", "A", "B")
    ]
    family["tree"] = {
        "screen": {"status": "unassessed", "missing": ["bootstrap replicates"]}
    }
    summary = _overview(family, True)
    assert summary["flagged_ids"] == ["A", "B"]
    assert (
        summary["tree_status"]
        == "Gene tree supplied · screen needs bootstrap replicates"
    )
    family["tree"]["screen"] = dict(
        status="assessed", flags=["B", "C"], lineages=[dict(incomplete=True, trials=[])]
    )
    assert _overview(family, True)["flagged_ids"] == ["A", "B", "C"]
    assert "incomplete" in _overview(family, True)["tree_status"]


def test_reference_locus_screen_counts_vouchers_per_gene():
    from twig.review.overview import _overview

    family = dict(
        family={"selected_source": "baseline"},
        exceptions=[],
        tree=None,
        placements={},
        copies={},
        seqs={},
    )

    def add(pid, voucher, gene, status="concordant_unique", split="", retained=True):
        family["placements"][pid] = dict(
            chrom="Chr1", gene=gene, disposition=status, split_flag=split
        )
        family["copies"][pid] = dict(assembly=voucher)
        if retained:
            family["seqs"][pid] = "AAA"

    for voucher in "ABCD":
        add(voucher, voucher, "common")
    add("A2", "A", "common")
    add("A3", "A", "other")
    add("A4", "A", "other")
    add("E1", "E", "other", status="competing_protein_loci")
    add("E2", "E", "other", split="one,two")
    add("E3", "E", "other", retained=False)
    add("E4", "E", "")
    row = _overview(family, False)
    result = row["reference_loci"]
    assert row["issues"] == ["rare_reference_locus"]
    assert row["flagged_ids"] == ["A3", "A4"]
    assert result["placed_vouchers"] == 4 and result["placed_copies"] == 7
    assert result["recurrent"] == [dict(chrom="Chr1", gene="common", vouchers=4)]
    assert result["flags"]["A3"]["sample_at"] == [dict(chrom="Chr1", gene="common")]
    # An independently observed second voucher removes the singleton nomination.
    add("E5", "E", "other")
    assert not _overview(family, False)["flagged_ids"]
    # A high copy count from one sample cannot establish a recurrent locus.
    for voucher in "BCD":
        del family["seqs"][voucher]
    assert not _overview(family, False)["reference_loci"]["recurrent"]


def test_reference_locus_recurrence_requires_broad_voucher_coverage():
    from twig.review.overview import _reference_locus_screen

    copies = {s: dict(assembly=s) for s in "ABCDEFG"}
    placements = {
        s: dict(
            chrom="Chr1",
            gene="common" if s in "ABCD" else s,
            disposition="concordant_unique",
        )
        for s in copies
    }
    family = dict(copies=copies, placements=placements, seqs=dict.fromkeys(copies))
    assert not _reference_locus_screen(family)["flags"]
    del family["seqs"]["G"]
    flags = _reference_locus_screen(family)["flags"]
    assert set(flags) == {"E", "F"}
    assert flags["E"]["sample_at"] == []


@pytest.mark.parametrize("prefix", ["", "attempts/id"])
def test_archived_sequence_uses_latest_verified_artifact(tmp_path, prefix):
    from twig.review.overview import _archived_record

    root = tmp_path / "twig-post" / "OG1"
    root.mkdir(parents=True)
    files = {}
    for stage, name, seq in [
        ("twig-pre", "pre.nt.fa", "AACCCC"),
        ("twig-align", "aligned.nt.fa", "---AACCCC"),
        ("twig-post", "filtered.nt.fa", "TTTCCC"),
    ]:
        path = tmp_path / prefix / stage / "OG1" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(
            (">B" if stage == "twig-post" else ">A copy") + "\n" + seq + "\n"
        )
        files[str(path.relative_to(tmp_path))] = digest_file(path)
    receipt = root / "family.json"
    receipt.write_text(json.dumps({"files": files}))
    families = {"OG1": dict(seqs={}, copies={"A": {}, "C": {}}, markers={})}
    data = dict(families=families, pins={str(receipt): digest_file(receipt)})

    def fetch(pid):
        return _archived_record(data, "OG1", pid, {"OG1": receipt})

    assert (
        fetch("A")["stage"] == "CDS alignment" and fetch("A")["sequence"] == "---AACCCC"
    )
    assert "sequence" not in fetch("C")
    with pytest.raises(KeyError):
        fetch("unknown")
    (tmp_path / prefix / "twig-align/OG1/aligned.nt.fa").write_text(">A\nCCC\n")
    with pytest.raises(TwigError):
        fetch("A")


def test_corset_pair_placement_priorities():
    from twig.review.overview import _overview
    from twig.seqlab.protein_identity import _encode

    members = ["A__" + _encode(f"TRINITY_DN1_c0_g1_i{i}.p1") for i in [5, 6]]
    first, second = members
    fam = dict(
        family={"selected_source": "align"},
        tree=None,
        exceptions=[
            dict(protein_id=p, trigger="trinity_corset_disagreement") for p in members
        ],
        copies={},
        seqs={},
        placements={},
    )
    for p, t, g, parent in [
        (first, "A", "g1", "Cluster-1"),
        (second, "A", "g2", "Cluster-2"),
        ("B__a", "B", "g1", "X"),
        ("B__b", "B", "g1", "Y"),
        ("B__c", "B", "g2", "Z"),
    ]:
        fam["seqs"][p] = "AAA"
        fam["copies"][p] = {"assembly": t}
        fam["placements"][p] = dict(
            gene=g, chrom="Chr1", parent=parent, disposition="concordant_unique"
        )

    def comparison():
        result = _overview(fam, False)
        assert result["flagged_ids"] == members
        return result["reference_loci"]["corset_pairs"][first][0]

    assert comparison() == dict(
        peer=second,
        status="distinct",
        gene="g1",
        peer_gene="g2",
        other_samples=1,
        peer_other_samples=1,
    )
    fam["placements"][second]["gene"] = "g1"
    assert comparison()["status"] == "shared"
    fam["placements"][second]["split_flag"] = "g1,g2"
    assert comparison()["status"] == "unresolved"
    fam["placements"][second].update(
        split_flag="", disposition="competing_protein_loci"
    )
    assert comparison()["status"] == "unresolved"
    fam["placements"][second]["parent"] = "Cluster-1"
    assert "corset_pairs" not in _overview(fam, False)["reference_loci"]
