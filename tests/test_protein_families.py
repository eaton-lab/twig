"""Cross-command protein identity, search integrity and clustering regressions."""

import csv
import gzip
import json
import os
import random
import shutil
import sys
from datetime import datetime, timezone

import numpy as np
import pytest

from twig.cli.main import main
from twig.seqlab import families, family_graph
from twig.seqlab.diamond_pw import _inputs, _inventory
from twig.cli.subcommands import get_parser_diamond_pw
from twig.utils.exceptions import TwigError


def _samples(tmp_path, second="Gene\nMAK", first="Gene kinase\nMAK"):
    for assembly, contents in (("A", first), ("B", second)):
        (tmp_path / f"{assembly}.fa").write_text(">" + contents + "\n")
    manifest = tmp_path / "samples.tsv"
    manifest.write_text("assembly\tpep\nA\tA.fa\nB\t" + str(tmp_path / "B.fa") + "\n")
    return manifest


def _preflight(path):
    args = get_parser_diamond_pw().parse_args(["--samples", str(path), "--check-only"])
    return _inventory(_inputs(args))


def test_shared_names_and_diagnostics(tmp_path):
    manifest = _samples(
        tmp_path,
        first="g|1.2_x functional note\nMK\n>A__g1.t2\nMK",
        second="g|1.2_x another note\nMK",
    )
    stage = tmp_path / "stage"
    stage.mkdir()
    args = get_parser_diamond_pw().parse_args(["--samples", str(manifest)])
    inventory = _inventory(_inputs(args), stage)
    assert sorted(s["count"] for s in inventory) == [1, 2]
    with (stage / "inventory.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert [r["protein_id"] for r in rows] == [
        "A__g_7c1.2_5fx",
        "A__g1.t2",
        "B__g_7c1.2_5fx",
    ]
    assert rows[0]["source_header"] == "g|1.2_x functional note"
    (tmp_path / "A.fa").write_text(">g1.t1 kinase\nM\n>g1.t1 partial kinase\nMK\n")
    with pytest.raises(
        TwigError, match="record 1 >g1.t1 kinase and record 2 >g1.t1 partial kinase"
    ):
        _preflight(manifest)
    (tmp_path / "A.fa").write_text(">g1.t1\nM\n>A__g1.t1\nMK\n")
    with pytest.raises(TwigError, match="duplicate protein"):
        _preflight(manifest)
    (tmp_path / "A.fa").write_text(">empty\n")
    with pytest.raises(TwigError, match="empty sequence"):
        _preflight(manifest)
    manifest.write_text("assembly\tpep\nBad__name\tA.fa\n")
    with pytest.raises(TwigError, match="samples.tsv:2.*Bad_name"):
        _preflight(manifest)
    for rows, message in [
        ("\tA.fa\n", "samples.tsv:2.*Sample"),
        ("A\tA.fa\nA\tB.fa\n", "samples.tsv:3.*A_2"),
    ]:
        manifest.write_text("assembly\tpep\n" + rows)
        with pytest.raises(TwigError, match=message):
            _preflight(manifest)
    manifest.write_text("assembly\tpep\nA\tA.fa\nA_\tB.fa\n")
    (tmp_path / "A.fa").write_text(">_x\nM\n")
    (tmp_path / "B.fa").write_text(">5fx\nM\n")
    with pytest.raises(TwigError, match="same ID A___5fx"):
        _preflight(manifest)
    assert main(f"prepare --samples {manifest} -o {tmp_path}/ambiguous") == 1


def test_hsps_and_reciprocal_thresholds(tmp_path):
    from scipy import sparse
    from twig.seqlab.orthogroup_cds import _sha256

    path = tmp_path / "hits.gz"
    with gzip.open(path, "wt") as f:
        f.write("0\t0\t91\n0\t1\t20\n0\t1\t14\n")
    assert family_graph._read_block(
        path, _sha256(path), (2, 2), True
    ).toarray().tolist() == [[0, 20], [0, 0]]
    with pytest.raises(TwigError, match="checksum"):
        family_graph._read_block(path, "wrong", (2, 2), True)
    # Both A proteins have reverse hits. Only the first is the best B->A hit.
    sparse.save_npz(tmp_path / "score-0-1.npz", sparse.csr_matrix([[9.0], [8.0]]))
    sparse.save_npz(tmp_path / "best-0-1.npz", sparse.csr_matrix([[1], [1]]))
    sparse.save_npz(tmp_path / "best-1-0.npz", sparse.csr_matrix([[1, 0]]))
    for mode in ("pair-fit", "geometric-rbh"):
        np.testing.assert_equal(
            family_graph._cutoffs(0, 2, [2, 1], mode, tmp_path), [9.0, 8.000001]
        )
    assert family_graph._length_fit(np.array([20.0]), np.array([40.0])) is None


def test_geometric_cutoff_transfers_distance_between_samples(tmp_path):
    from scipy import sparse

    # The first query has RBHs in both samples and establishes a score ratio
    # of 1:5. The second has only a close-assembly RBH, so only its geometric
    # cutoff is relaxed from 100 to 20 by the additional assembly.
    for j, scores in [(1, [100.0, 100.0]), (2, [20.0, 0.0])]:
        score = sparse.diags(scores, format="csr")
        mask = score.sign()
        sparse.save_npz(tmp_path / f"score-0-{j}.npz", score)
        sparse.save_npz(tmp_path / f"best-0-{j}.npz", mask)
        sparse.save_npz(tmp_path / f"best-{j}-0.npz", mask)
    np.testing.assert_allclose(
        family_graph._cutoffs(0, 3, [2] * 3, "pair-fit", tmp_path), [20, 100]
    )
    np.testing.assert_allclose(
        family_graph._cutoffs(0, 3, [2] * 3, "geometric-rbh", tmp_path), [20, 20]
    )


def test_mcl_rejects_bad_partitions(tmp_path):
    path = tmp_path / "result"
    for text in (
        "begin\n0 0 0 $\n)\n",
        "begin\n0 0 33 $\n)\n",
        "begin\n0 0\n",
        "begin\n0 0 $\n)\n",
    ):
        path.write_text(text)
        with pytest.raises(TwigError):
            families._read_mcl(path, 3)


@pytest.mark.parametrize(
    "output_kind,options,expected",
    [
        (
            "directory",
            "--threads 10",
            "Output path {output} already exists. Choose a new output directory.",
        ),
        (
            "symlink",
            "",
            "Output path {output} already exists. Choose a new output directory.",
        ),
        (None, "--threads 0", "--threads must be at least 1 (got 0)."),
        (None, "--inflation 1", "--inflation must be greater than 1 (got 1.0)."),
        (None, "--inflation nan", "--inflation must be finite (got nan)."),
    ],
)
def test_families_validation_errors(tmp_path, capsys, output_kind, options, expected):
    output = tmp_path / "families"
    if output_kind == "directory":
        output.mkdir()
    elif output_kind == "symlink":
        output.symlink_to(tmp_path / "missing")
    assert main(f"families -s {tmp_path / 'search'} -o {output} {options}") == 1
    captured = capsys.readouterr()
    assert not captured.out
    errors = [
        line.split(" | ERROR | ", 1)[1]
        for line in captured.err.splitlines()
        if " | ERROR | " in line
    ]
    assert errors == [expected.format(output=output)]


def test_search_cluster_prepare_real_tools(tmp_path, capsys, monkeypatch):
    diamond = shutil.which("diamond")
    mcl = os.environ.get("TWIG_TEST_MCL") or shutil.which("mcl")
    if not (diamond and mcl):
        pytest.skip("integration requires DIAMOND and MCL")
    randomizer = random.Random(434)
    codons = dict(
        zip(
            "ACDEFGHIKLMNPQRSTVWY",
            "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTT ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT".split(),
        )
    )
    proteins = [
        "M" + "".join(randomizer.choices(list(codons), k=n))
        for n in (88, 130, 169, 201, 102)
    ]
    manifest = tmp_path / "samples.tsv"
    manifest.write_text("assembly\tpep\tcds\nA\tA.fa\tA.cds\nB\tB.fa\tB.cds\n")
    for assembly in ("A", "B"):
        seqs = proteins if assembly == "A" else proteins[:-1]
        (tmp_path / f"{assembly}.fa").write_text(
            "".join(f">id{j} note\n{p}\n" for j, p in enumerate(seqs))
        )
        (tmp_path / f"{assembly}.cds").write_text(
            "".join(
                f">id{j}\n{''.join(codons[c] for c in p)}\n"
                for j, p in reversed(list(enumerate(seqs)))
            )
        )
    search = tmp_path / "search"
    options = (
        f"diamond-pw --samples {manifest} -o {search} -j 2 -t 1 --binary {diamond}"
    )
    assert main(options + " --check-only") == 0 and not search.exists()
    assert main(options) == 0
    receipt = json.loads((search / "search.json").read_text())
    assert len(receipt["hits"]) == 4
    times = {
        r["path"]: (search / r["path"]).stat().st_mtime_ns for r in receipt["hits"]
    }
    assert main(options) == 0
    assert times == {p: (search / p).stat().st_mtime_ns for p in times}
    damaged = "hits-0-1.tsv.gz"
    (search / damaged).write_bytes(b"interrupted")
    assert main(options) == 0
    assert all(
        (search / p).stat().st_mtime_ns == t for p, t in times.items() if p != damaged
    )
    with gzip.open(search / damaged, "rt") as repaired:
        assert repaired.readline().count("\t") == 2
    for mode in ("pair-fit", "geometric-rbh"):
        out = tmp_path / mode
        capsys.readouterr()
        invocation = f"families --search {search} --scoring {mode} --mcl {mcl} -o {out}"
        started = datetime.now(timezone.utc)
        if mode == "pair-fit":
            expected_command = ["/env/bin/twig", *invocation.split()]
            with monkeypatch.context() as patch:
                patch.setattr(sys, "argv", expected_command)
                assert main() == 0
        else:
            expected_command = ["twig", *invocation.split()]
            assert main(invocation) == 0
        finished = datetime.now(timezone.utc)
        groups = out / "memberships.tsv"
        captured = capsys.readouterr()
        assert captured.out.splitlines() == [str(groups)]
        metadata = json.loads((out / "twig-families.json").read_text())
        assert metadata["command"] == expected_command
        assert started <= datetime.fromisoformat(metadata["started_at"]) <= finished
        assert (
            0
            <= metadata["elapsed_seconds"]
            <= (finished - started).total_seconds() + 0.001
        )
        expected_messages = (
            "Starting family inference",
            "Verified 9 proteins across 2 samples",
            f"Normalizing 4 directed hit blocks with {mode} scoring (worker limit: 1)",
            "Estimating graph cutoffs",
            "Writing sparse MCL graph for 9 proteins",
            "(inflation: 1.2, threads: 1)",
            "MCL finished",
            (
                f"Clustering complete: {metadata['families']} families, "
                f"{metadata['assigned']} assigned proteins, "
                f"{metadata['unassigned']} unassigned proteins"
            ),
            "Wrote memberships.tsv, unassigned.tsv, twig-families.json and mcl.log",
        )
        for message in expected_messages:
            assert message in captured.err
        assert metadata["inventory_sha256"] == receipt["inventory_sha256"]
        with groups.open() as stream:
            members = list(csv.DictReader(stream, delimiter="\t"))
        assert len(members) == 9
        assigned = {r["protein_id"]: r["orthogroup"] for r in members}
        assert not assigned["A__id4"]
        assert all(
            assigned[f"A__id{i}"] == assigned[f"B__id{i}"] != "" for i in range(4)
        )
        assert set(assigned.values()) == {"", "OG1", "OG2", "OG3", "OG4"}
        prepared = tmp_path / (mode + "-prepared")
        assert (
            main(f"prepare --samples {manifest} --groups {groups} -o {prepared}") == 0
        )
        seqfiles = list((prepared / "orthogroups").rglob("*.fa"))
        assert len(seqfiles) == 4
        # Every CDS resolves by identity despite the reversed CDS FASTA.
        for p in seqfiles:
            from twig.locus.annotation import _fasta

            for header, seq in _fasta(p):
                j = int(header.split("__id")[1])
                assert seq == "".join(codons[c] for c in proteins[j])
    (tmp_path / "A.fa").write_text(
        (tmp_path / "A.fa").read_text().replace(proteins[0], "W" + proteins[0][1:])
    )
    linked = tmp_path / "submitted-groups.tsv"
    linked.symlink_to(groups)
    assert (
        main(f"prepare --samples {manifest} --groups {linked} -o {tmp_path}/stale") == 1
    )
    assert not (tmp_path / "stale").exists()


def test_all_unassigned_handoff(tmp_path):
    manifest = _samples(tmp_path)
    manifest.write_text("assembly\tpep\tcds\nA\tA.fa\tA.cds\nB\tB.fa\tB.cds\n")
    for assembly in ("A", "B"):
        (tmp_path / f"{assembly}.cds").write_text(">Gene\nATGGCTAAA\n")
    groups = tmp_path / "memberships.tsv"
    groups.write_text("orthogroup\tassembly\tprotein_id\n\tA\tA__Gene\n\tB\tB__Gene\n")
    prepared = tmp_path / "prepared"
    assert (
        main(
            f"prepare --samples {manifest} --groups {groups} --min-samples 2 -o {prepared}"
        )
        == 0
    )
    with (prepared / "orthogroups/unassigned.tsv").open() as stream:
        assert {r["protein_id"] for r in csv.DictReader(stream, delimiter="\t")} == {
            "A__Gene",
            "B__Gene",
        }
    assert not list((prepared / "orthogroups").rglob("*.fa"))
