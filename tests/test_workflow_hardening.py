"""Regressions for portable alignments and sample-specific transcript origins."""

import csv
import json
import subprocess
import sys

import numpy as np
import pytest
from twig.cli.main import main
from twig.seqlab import align_cds, align_post, align_pre
from twig.seqlab.isoform_naming import groups_from_parent_map
from twig.utils import TwigError
from twig.utils.stages import _bounded_command


def test_duplicate_fasta_tokens_and_long_overlap(tmp_path):
    path = tmp_path / "dupes.fa"
    path.write_text(">id note\nAAA\n>id other\nGGG\n")
    for parse in (
        align_post.parse_fasta_to_dict,
        align_pre.parse_fasta,
        align_cds._parse_fasta_records,
    ):
        with pytest.raises(TwigError, match="repeated FASTA identifier"):
            parse(path)
    assert align_post.overlap_matrix(np.ones((2, 65537), dtype=bool))[0, 1] == 65537


def test_timeout_reaps_children(tmp_path):
    marker = tmp_path / "finished"
    argv = [sys.executable, "-c", "import time; time.sleep(10)"]
    with marker.open("w") as stream, pytest.raises(subprocess.TimeoutExpired):
        _bounded_command(argv, tmp_path, None, stream, 0.1)


def test_transcriptome_handoff_non_scoped_and_qc(tmp_path):
    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        "assembly\tcds\tpep\tassembler_parent_map\tsource_kind\tgenetic_code\nA\ta.cds\tpep\tparents\ttranscriptome\t1\nB\tb.cds\tpep\t\ttranscriptome\t2\n"
    )
    (tmp_path / "a.cds").write_text(">id\nATGTAA\n>frag\nATGTAACCC\n")
    (tmp_path / "b.cds").write_bytes((tmp_path / "a.cds").read_bytes())
    (tmp_path / "pep").write_text(">id\nM\n>frag\nMP\n")
    (tmp_path / "parents").write_text("protein_id\tparent_id\nid\ttrinity_g1\n")
    groups = tmp_path / "groups.tsv"
    groups.write_text("Orthogroup\tA\tB\nOG1\tid, frag\tid, frag\n")
    out = tmp_path / "prepared"
    assert (
        main(
            f"prepare --samples {manifest} --groups {groups} --infer-unassigned --min-samples 2 -o {out}"
        )
        == 0
    )
    stats = json.loads((out / "prepare.json").read_text())
    assert stats["translation_qc"]["by_assembly"] == {
        "A": {"consistent": 1, "mismatch": 1},
        "B": {"unassessed": 2},
    }
    assert not (out / "locus-validate.json").exists()
    with (out / "translation-qc.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [
        (r["protein_id"], r["internal_stops"])
        for r in rows
        if r["pair_consistency"] == "mismatch"
    ] == [("A__frag", "1")]
    path = out / "orthogroups/OG1/isoform-parents.tsv"
    groups, evidence = groups_from_parent_map(
        ["A__id", "A__frag", "B__id", "B__frag"], path
    )
    assert len(groups) == 4
    assert evidence["A__id"] == "explicit_assembler_parent"
    assert evidence["B__id"] == "unresolved_parent"
    assert "A__id\tA\t\ttrinity_g1\tassembler" in path.read_text()


def test_tree_v4_copy_reconciliation():
    import toytree
    from twig.hgt.alien_tree import nsamples_in_hgt_containing_clade

    if not toytree.__version__.startswith("4."):
        pytest.skip("v4 API regression")
    species = toytree.tree("(((a,b),c),d);")
    gene = toytree.tree("((((a,b),b),c),d);")
    snapshot = gene.write()
    assert nsamples_in_hgt_containing_clade(species, gene, gene[0]) == 1
    assert gene.write() == snapshot


def test_transcript_coordinates_both_strands_and_mismatch(tmp_path):
    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        "assembly\tcds\tpep\tsource_kind\ttranscripts\tgff\nA\tcds\tpep\ttranscriptome\trna.fa\torfs.gff\n"
    )
    (tmp_path / "cds").write_text(">p\nATGTAA\n>m\nATGTAA\n>bad\nATGTAA\n")
    (tmp_path / "pep").write_text(">p\nM\n>m\nM\n>bad\nM\n")
    (tmp_path / "rna.fa").write_text(">t1\nATGTAAGCC\n>t2\nCGTTACAT\n>t3\nGATTAC\n")
    rows = [("t1", "p", 1, 6, "+"), ("t2", "m", 3, 8, "-"), ("t3", "bad", 1, 6, "+")]
    (tmp_path / "orfs.gff").write_text(
        "".join(
            f"{contig}\torf\t{ft}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attr}\n"
            for contig, p, start, end, strand in rows
            for ft, phase, attr in (
                ("mRNA", ".", f"ID={p};Parent=gene.{p}"),
                ("CDS", "0", f"ID=cds.{p};Parent={p}"),
            )
        )
    )
    out = tmp_path / "prepared"
    assert main(f"prepare --samples {manifest} -o {out}") == 0
    with (out / "translation-qc.tsv").open() as f:
        evidence = list(csv.DictReader(f, delimiter="\t"))
    assert [row["transcript_CDS_extraction"] for row in evidence] == [
        "consistent",
        "consistent",
        "mismatch",
    ]
    assert all(row["pair_consistency"] == "consistent" for row in evidence)


def test_resume_verified_artifacts_and_timeout_retry(tmp_path, monkeypatch):
    from twig.seqlab import align

    source = tmp_path / "input.fa"
    source.write_text(">A__x\nATG\n>B__y\nATG\n")
    calls = []

    def fake(argv, cwd, env, stream, timeout, *, pass_fds=()):
        assert not pass_fds
        calls.append(timeout)
        if len(calls) == 1:
            raise subprocess.TimeoutExpired(argv, timeout)
        (cwd / "filtered.nt.fa").write_bytes(source.read_bytes())
        (cwd / "stages.json").write_text('{"align-post":{"status":"completed"}}')
        return 0

    monkeypatch.setattr(align, "_bounded_command", fake)

    def run():
        return align._family(
            ("OG1", (source, None)),
            root=tmp_path,
            policy={"min_samples": 2},
            post_options=[],
            timeout=2,
        )

    assert run()[0][1] == "timeout"
    family, copies = run()
    assert family[1:3] == ("completed", "eligible") and len(copies) == 2
    assert all(r[-1] == "retained" for r in copies)
    assert list(run()[0]) == list(family) and len(calls) == 2
    prior = tmp_path / family[-2]
    prior.write_text(">A__x\nATG\n")
    assert run()[0][-2] != family[-2] and len(calls) == 3
    assert len(dict(align._unique_fasta(prior))) == 1


def test_tree_filter_population_minimum_on_actual_tree_tips(tmp_path):
    trees = tmp_path / "trees"
    trees.write_text("((A__1,B__1),(C__1,D__1));\n((A__1,B__1),(B__2,D__1));\n")
    imap = tmp_path / "imap"
    imap.write_text("A focal\nB other\nC required\nD other\n")
    minima = tmp_path / "minima"
    minima.write_text("focal 1\nrequired 1\nother 2\n")
    out = tmp_path / "filtered"
    assert main(f"tree-filter -i {trees} -I {imap} -M {minima} -d __ -o {out}") == 0
    assert len(out.read_text().splitlines()) == 1
    assert "C__1" in out.read_text()
