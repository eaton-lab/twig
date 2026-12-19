"""Check calibration isolation, native evidence, coverage and cache validation."""

import csv
import json
import random
import shutil
from argparse import Namespace

import numpy as np
import pytest
from scipy import sparse
from twig.cli.main import main
from twig.seqlab import calibration_evidence as evidence
from twig.seqlab import calibration_score as score
from twig.seqlab.families_refine import _partition
from twig.seqlab.native_neighborhoods import _pairs
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def test_bracketed_paralogs_and_equal_best():
    left = {"a": -1, "b": 1}
    right = {"c": -1, "d": 1}
    assert _pairs(["A", "B", "A", "B"], [left, left, right, right]) == (
        {(0, 1), (2, 3)},
        {(0, 3), (1, 2)},
    )
    assert _pairs(["A", "B", "B"], [left, left, left]) == (set(), set())
    values, ids = evidence._best(sparse.csr_matrix([[0, 0], [9, 9], [7, 9], [0, 0]]))
    assert ids.tolist() == [-1, -1, 1, -1]
    assert values.tolist() == [0, 9, 9, 0]


def test_cross_clade_controls_require_distinct_loci(tmp_path, monkeypatch):
    samples = ["A", "B", "C"]
    args = Namespace(hgt_group=["A=B"], prepared=True)
    groups = evidence._clades(args, set(samples), False)
    with pytest.raises(TwigError):
        evidence._clades(args, set(samples), True)
    with pytest.raises(TwigError):
        evidence._clades(
            Namespace(hgt_group=["A=B,C"], prepared=True), set(samples), False
        )
    hits = {
        (0, 1): [[80], [100]],
        (1, 0): [[80, 100]],
        (0, 2): [[100], [5]],
        (2, 0): [[100, 5]],
    }
    monkeypatch.setattr(
        evidence,
        "_hit_index",
        lambda source: {k: dict(path="x", sha256=k) for k in hits},
    )
    monkeypatch.setattr(
        evidence, "_read_block", lambda path, k, *args: sparse.csr_matrix(hits[k])
    )

    def run(locus):
        return evidence._challenge(
            tmp_path, {}, range(4), [[1, 2], [3], [4]], locus, samples, groups
        )["group1"]

    assert run({0: 0, 1: 1}) == [(100.0, 0, 3, 1, 2, 80.0, 100.0)]
    assert not run({0: 0, 1: 0})
    hits[0, 2] = [[85], [5]]
    assert not run({0: 0, 1: 1})


def test_cases_and_coverage(tmp_path):
    path = tmp_path / "hgt.tsv"
    header = "query\tdistant\tnative\trelative\n"
    path.write_text(header + "a\tb\tc\td\n")
    index = dict(zip("abcd", range(4)))
    assert evidence._read_cases(path, index, ["A", "B", "A", "C"]) == [(0, 1, 2, 3)]
    with pytest.raises(TwigError):
        evidence._read_cases(path, index, ["A", "B", "B", "C"])
    path.write_text(header + "a\tb\tc\td\na\tb\tc\td\n")
    with pytest.raises(TwigError):
        evidence._read_cases(path, index, ["A", "B", "A", "C"])
    idx = np.array([[0, 1, 2, 3]])
    result = score._signal(np.array([0, 0, 0, 0]), np.array([3]), idx, 4)
    assert result["complete"][0] and not result["eligible"][0]
    result = score._signal(np.array([0, 0, 2, 0]), np.array([3]), idx, 3)
    assert result["pair"][0] and not result["trio"][0]


def test_split_inside_parent_only(tmp_path):
    # The second child sees an extra assembly only via a merger outside OG1.
    # Two haplotypes of A cannot substitute for that assembly inside the parent.
    base = np.array([0] * 6 + [6, 6])
    samples = np.array([0, 2, 4, 0, 0, 2, 4, 0])
    labels = np.array([0, 0, 0, 3, 3, 3, 3, 7])
    args = Namespace(large=6, min_samples=3, min_retained=0.8)

    def split(retained):
        return next(
            score._children(
                base,
                labels,
                samples,
                np.bincount(base, minlength=8),
                np.array([0]),
                ["OG1"] * 6 + ["OG2"] * 2,
                1.8,
                np.array([retained]),
                args,
            )
        )

    assert split(1)["status"] == "fewer_than_two_eligible_children"
    samples[4] = 4
    assert split(0.7)["status"] == "low_link_retention"
    assert split(0.8)["status"] == "candidate"
    assert split(np.nan)["status"] == "size_only"
    assert split(0.8)["largest"] == 3
    ids = [(str(t), f"p{i}") for i, t in enumerate(samples)]
    np.save(tmp_path / "1.8.npy", labels)
    cases = [
        {
            "query": "p0",
            "distant": "p1",
            "native": "p3",
            "relative": "p2",
            "family": "OG1",
            "1.2": 1,
        }
    ]
    score._split_report(
        tmp_path,
        [split(0.8)],
        np.array([0]),
        np.bincount(base, minlength=8),
        ["OG1"] * 6 + ["OG2"] * 2,
        args,
        base,
        ids,
        samples,
        cases,
        1.2,
    )
    assert cases[0]["alignment_check"] == "split_across_children"
    assert _read(tmp_path / "alignment-groups.tsv")[0]["hgt_at_risk"] == "1"
    rows = _read(tmp_path / "alignment-members.tsv")
    assert len(rows) == 6
    assert {r["protein_id"] for r in rows} == {f"p{i}" for i in range(6)}
    assert {r["child"] for r in rows} == {"p0", "p3"}


def test_cached_failure_is_never_recommended(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    args = Namespace(reuse=tmp_path)
    log = tmp_path / "3.0.log"
    log.write_text("___ [mclvInflate] warning: nonpositive sum <0.0>\n")
    assert "rejected" in _partition(args, None, out, 3, 3.0, {"inflation": 3.0}, None)
    log.write_text("[mcl] cut <3> instances of overlap\n")
    data = tmp_path / "3.0.npy"
    np.save(data, [1, 1, 1])
    with pytest.raises(TwigError, match="Invalid cached membership"):
        _partition(args, None, out, 3, 3.0, {"sha256": digest_file(data)}, None)


@pytest.mark.skipif(
    not (shutil.which("diamond") and shutil.which("mcl")),
    reason="requires DIAMOND and MCL",
)
def test_families_refine_cli(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    rng = random.Random(870)
    seq = "".join(
        f">p{i}\nM{''.join(rng.choices('ACDEFGHIKLMNPQRSTVWY',k=100+i))}\n"
        for i in range(8)
    )
    (tmp_path / "a.fa").write_text(seq)
    (tmp_path / "samples.tsv").write_text("assembly\tpep\nA\ta.fa\nB\ta.fa\nC\ta.fa\n")
    assert main("diamond-pw --samples samples.tsv -o search --threads 1") == 0
    assert main("families -i search -o families") == 0
    before = {p: digest_file(p) for p in (tmp_path / "families").iterdir()}
    options = "families-refine -i search -f families --inflation 1.4 "
    capsys.readouterr()
    assert main(options + "-o calibration") == 0
    assert capsys.readouterr().out.strip() == str(
        tmp_path / "calibration/recommendations.tsv"
    )
    report = tmp_path / "calibration"
    meta = json.loads((report / "results.json").read_text())
    assert meta["baseline"] == 1.2
    assert [r["source"] for r in meta["grid"]] == ["baseline", "mcl"]
    assert all(
        r["inflation"] == "unassessed" for r in _read(report / "recommendations.tsv")
    )
    assert main(options + "-o replay --reuse calibration --mcl missing") == 0
    assert (tmp_path / "replay/neighborhoods.tsv").read_bytes() == (
        report / "neighborhoods.tsv"
    ).read_bytes()
    assert main(options + "-o replay") == 1
    # Extend the original manifest without repeating the protein searches.
    codon = dict(
        zip(
            "ACDEFGHIKLMNPQRSTVWY",
            "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTT ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT".split(),
        )
    )
    dna = []
    gff = ["##gff-version 3"]
    cds = []
    pos = 1
    for idx, protein in enumerate(seq.splitlines()[1::2]):
        nt = "".join(codon[c] for c in protein)
        cds.append(f">p{idx}\n{nt}\n")
        dna.append(nt)
        end = pos + len(nt) - 1
        for kind, phase, attrs in [
            ("gene", ".", f"ID=g{idx}"),
            ("mRNA", ".", f"ID=p{idx};Parent=g{idx}"),
            ("CDS", "0", f"Parent=p{idx}"),
        ]:
            gff.append(f"chr1\ttest\t{kind}\t{pos}\t{end}\t.\t+\t{phase}\t{attrs}")
        pos = end + 1
    (tmp_path / "genome.fa").write_text(">chr1\n" + "".join(dna) + "\n")
    (tmp_path / "cds.fa").write_text("".join(cds))
    (tmp_path / "a.gff").write_text("\n".join(gff) + "\n")
    (tmp_path / "samples.tsv").write_text(
        "assembly\tpep\tcds\tgff\tgenome\n"
        + "".join(f"{t}\ta.fa\tcds.fa\ta.gff\tgenome.fa\n" for t in "ABC")
    )
    (tmp_path / "study.tsv").write_text(
        "contrast\tmode\tfocal\trelatives\ntip\tterminal\tA\tB\n"
    )
    assert (
        main(
            "prepare -i samples.tsv -g families/memberships.tsv --min-samples 3 -o prepared"
        )
        == 0
    )
    native = tmp_path / "prepared/neighborhoods"
    coverage = _read(native / "annotation-coverage.tsv")
    assert len(coverage) == 3 and all(r["linked"] == "8" for r in coverage)
    short = "families-refine -i prepared --study-design study.tsv --min-samples 3 --inflation 1.4 --reuse calibration "
    assert main(short + "-o nested") == 0
    rows = _read(tmp_path / "nested/study-retention.tsv")
    assert len(rows) == 2 and all(
        r["comparisons"] == "0" and r["rate"] == "unassessed" for r in rows
    )
    (native / "loci.tsv.gz").write_bytes(b"damaged")
    assert main(short + "-o stale") == 1
    assert not (tmp_path / "stale").exists()
    (report / "1.4.npy").write_bytes(b"damaged")
    assert main(options + "-o broken --reuse calibration") == 1
    assert not (tmp_path / "broken").exists()
    assert before == {p: digest_file(p) for p in before}


def test_training_excludes_test_fold_and_ties_preserve_baseline():
    rows = [
        dict(fold="train", inflation=1.1, rate=0.7),
        dict(fold="test", inflation=1.1, rate=1),
        dict(fold="train", inflation=1.2, rate=0.7),
        dict(fold="test", inflation=1.2, rate=0),
    ]
    assert score._best(rows, "rate", 1.2) == 1.2
    assert score._best(rows[1::2], "rate", 1.2) == ""
    assert score._best(rows, "rate", 1.1) == 1.1


def test_scores_include_hgt_gain_and_keep_parents(tmp_path):
    args = Namespace(min_samples=3, large=3, min_retained=0.8)
    base = np.array([0, 0, 0, 3, 3, 3])
    samples = ["A", "B", "C", "A", "B", "C"]
    ids = [(t, f"{t}__p{i}") for i, t in enumerate(samples)]
    family = next(f"OG{i}" for i in range(100) if score._fold(f"OG{i}") == "train")
    groups = [family] * 3 + ["OTHER"] * 3
    grid = []
    for inflation, partition in [(1.1, np.zeros_like(base)), (1.2, base)]:
        path = tmp_path / f"{inflation}.npy"
        np.save(path, partition)
        grid.append(dict(inflation=inflation, sha256=digest_file(path)))
    result = score._score(
        args, tmp_path, 1.2, grid, base, groups, ids, samples, {}, [(0, 1, 3, 2)]
    )
    assert result["all"] == {"balanced": "", "signal": 1.1}
    (record,) = _read(tmp_path / "case-history.tsv")
    assert record["query"] == "A__p0" and record["1.1"] == "1" and record["1.2"] == "0"
    assert all(
        row["status"] == "keep_parent"
        for row in _read(tmp_path / "alignment-groups.tsv")
    )
    assert not _read(tmp_path / "alignment-members.tsv")


def test_co_descendants_can_hide_a_shared_copy(tmp_path, monkeypatch):
    from twig.seqlab.study_design import _study

    path = tmp_path / "design.tsv"
    path.write_text(
        "contrast\tmode\tfocal\trelatives\n"
        "tip\tterminal\tA,B\tC\n"
        "stem\tancestral\tA,B\tC\n"
    )
    samples = list("ABCD")
    contrasts = _study(path, set(samples))
    assert contrasts["stem"]._pools("A", set(samples)) == ({"C"}, {"D"})
    # The shared copy in B outscores the outside match in D. A second
    # A locus is the reciprocal match to the near comparison in C.
    hits = {
        (0, 1): [[130, 1], [1, 130]],
        (1, 0): [[130, 1], [1, 130]],
        (0, 2): [[80], [100]],
        (2, 0): [[80, 100]],
        (0, 3): [[100], [5]],
        (3, 0): [[100, 5]],
        (1, 2): [[100], [80]],
        (2, 1): [[100, 80]],
        (1, 3): [[50], [40]],
        (3, 1): [[50, 40]],
    }
    reads = []

    def read(path, k, *args):
        reads.append(k)
        return sparse.csr_matrix(hits[k])

    monkeypatch.setattr(
        evidence,
        "_hit_index",
        lambda source: {k: dict(path="x", sha256=k) for k in hits},
    )
    monkeypatch.setattr(evidence, "_read_block", read)
    cases = evidence._challenge(
        tmp_path,
        {},
        range(6),
        [[1, 1], [1, 1], [1], [1]],
        {i: i for i in range(6)},
        samples,
        contrasts,
    )
    assert cases["tip"] == []
    assert cases["stem"] == [(100.0, 0, 5, 1, 4, 80.0, 100.0)]
    assert reads.count((0, 2)) == reads.count((2, 0)) == 1


@pytest.mark.parametrize(
    "row",
    [
        "",
        "foo\tterminal\tA\tA",
        "foo\tterminal\tA\tX",
        "foo\tstem\tA\tB",
        "foo\tterminal\tA\t",
        "foo\tterminal\tA,B\tC",
        "foo\tancestral\tA\tB",
        "foo\tterminal\tA\tB\nfoo\tterminal\tB\tC",
    ],
)
def test_invalid_study_design(tmp_path, row):
    from twig.seqlab.study_design import _study

    path = tmp_path / "design.tsv"
    path.write_text("contrast\tmode\tfocal\trelatives\n" + row + "\n")
    with pytest.raises(TwigError):
        _study(path, set("ABC"))


def test_no_transcript_neighborhoods():
    from twig.seqlab.native_neighborhoods import _available

    meta = dict(
        assemblies={t: dict(gff="annotation.gff", genome="assembly.fa") for t in "ABC"},
        effective_parent_maps={"A": "map", "B": "map"},
        source_kind={"B": "transcriptome"},
    )
    assert _available(meta) == {"A"}


def test_allele_pairs_need_reciprocal_hits_and_shared_flanks(tmp_path, monkeypatch):
    import gzip

    from twig.seqlab import allele_pairs as ap

    source = dict(
        assemblies=[dict(assembly="S_h1"), dict(assembly="S_h2"), dict(assembly="T")],
        assembly_identities={
            "S_h1": dict(sample="S", haplotype="1"),
            "S_h2": dict(sample="S", haplotype="2"),
            "T": dict(sample="T", haplotype=""),
        },
    )
    assert ap._phased(source) == {"S": ["S_h1", "S_h2"]}
    ids = [("S_h1", f"S_h1__p{i}") for i in range(3)]
    ids += [("S_h2", f"S_h2__p{i}") for i in range(3, 6)]
    lengths = [np.ones(3), np.ones(3)]
    # p0/p3 are reciprocal and share flanks; p1/p4 are reciprocal without
    # shared flanks; p2 ties between p4 and p5 and is never paired.
    hits = {
        (0, 1): [[100, 0, 0], [0, 90, 0], [0, 50, 50]],
        (1, 0): [[100, 0, 0], [0, 90, 0], [0, 0, 50]],
    }
    monkeypatch.setattr(
        ap, "_hit_index", lambda source: {k: dict(path="x", sha256=k) for k in hits}
    )
    monkeypatch.setattr(
        ap, "_read_block", lambda path, k, *args: sparse.csr_matrix(hits[k])
    )
    flanks = {
        0: {-2: "F1", -1: "F2", 1: "F3", 2: "F4"},
        1: {-1: "F5", 1: "F6"},
        2: {-1: "F9", 1: "F10"},
    }
    flanks.update({3: flanks[0], 4: {-1: "F7", 1: "F8"}, 5: flanks[2]})
    with gzip.open(tmp_path / "loci.tsv.gz", "wt") as f:
        print("assembly", "family", "proteins", "neighbors", sep="\t", file=f)
        for i, (assembly, protein) in enumerate(ids):
            blob = json.dumps(flanks[i]).replace('"', '""')
            print(assembly, f"OG{i % 3}", protein, f'"{blob}"', sep="\t", file=f)
    pairs = ap.call_allele_pairs(tmp_path, source, ids, lengths, tmp_path)
    assert pairs == [("S", "S_h1__p0", "S_h2__p3", 100.0, 4)]
    base = np.array([0, 1, 2, 3, 1, 2])
    index = {p: i for i, (_, p) in enumerate(ids)}
    ap.write_allele_pairs(tmp_path / "pairs.tsv.gz", pairs, base, index)
    with gzip.open(tmp_path / "pairs.tsv.gz", "rt") as f:
        (row,) = csv.DictReader(f, delimiter="\t")
    assert row["baseline_together"] == "0" and row["assembly_b"] == "S_h2"


def test_allele_retention_scores_and_limits_splits(tmp_path):
    args = Namespace(min_samples=2, large=4, min_retained=0.8)
    # Two phased samples A and B, with alleles (0,1) and (2,3) at baseline.
    base = np.array([0, 0, 0, 0])
    samples = ["A", "A", "B", "B"]
    ids = [(t, f"{t}__p{i}") for i, t in enumerate(samples)]
    family = next(f"OG{i}" for i in range(100) if score._fold(f"OG{i}") == "train")
    groups = [family] * 4
    grid = []
    # Inflation 1.4 keeps both samples in each child but splits both pairs.
    for inflation, partition in [(1.2, base), (1.4, np.array([0, 1, 0, 1]))]:
        path = tmp_path / f"{inflation}.npy"
        np.save(path, partition)
        grid.append(dict(inflation=inflation, sha256=digest_file(path)))
    alleles = dict(pairs=np.array([[0, 1], [2, 3]]), samples=["A", "B"])
    result = score._score(
        args, tmp_path, 1.2, grid, base, groups, ids, samples, {}, [], alleles=alleles
    )
    assert result["all"]["alleles"] == 1.2
    rows = _read(tmp_path / "alleles.tsv")
    full = {(r["inflation"], r["panel"]): r for r in rows if r["fold"] == "full"}
    assert full["1.4", "all"]["together"] == "0" and full["1.4", "all"]["loss"] == "2"
    assert full["1.2", "sample:A"]["rate"] == "1.0"
    (rec,) = [
        r
        for r in _read(tmp_path / "recommendations.tsv")
        if r["objective"] == "allele_retention"
    ]
    assert rec["inflation"] == "1.2"
    (option,) = _read(tmp_path / "split-options.tsv")
    assert option["status"] == "low_allele_retention"
    assert option["allele_retention"] == "0.0"
