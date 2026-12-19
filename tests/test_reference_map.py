"""Exercise multi-reference workflows with short synthetic locus panels."""

import csv
import json
import random
import shutil
from itertools import product
from pathlib import Path

import pytest
from loguru import logger

from twig.cli.main import main as twig
from twig.locus.annotation import _translate
from twig.locus.projection_calls import _call, _protect
from twig.locus.reference_index import _brackets
from twig.locus.reference_map import _check_prepared_phases
from twig.locus.reference_projection import _catalog
from twig.seqlab.homolog_blocks import _protect_mapped_codons
from twig.seqlab.locus_evidence import _combine
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _fixture(root):
    rng = random.Random(223)
    codons = [
        "".join(x)
        for x in product("ACGT", repeat=3)
        if "".join(x) not in {"TAG", "TGA", "TAA"}
    ]
    seqs = ["ATG" + "".join(rng.choices(codons, k=170)) + "TAA" for _ in range(4)]
    fasta = "".join(f">t{i}\n{s}\n" for i, s in enumerate(seqs))
    pep = "".join(f">t{i}\n{_translate(s)[:-1]}\n" for i, s in enumerate(seqs))
    (root / "cds").write_text(fasta)
    (root / "pep").write_text(pep)
    (root / "parents").write_text(
        "protein_id\tparent_id\n" + "".join(f"t{i}\tparent{i // 2}\n" for i in range(4))
    )
    gff = ""
    bases = "A" * 150
    for i, seq in enumerate(seqs):
        start = len(bases) + 1
        bases += seq
        gff += f"chr\t.\tmRNA\t{start}\t{len(bases)}\t.\t+\t.\tID=t{i};Parent=g{i}\nchr\t.\tCDS\t{start}\t{len(bases)}\t.\t+\t0\tParent=t{i}\n"
        bases += "A" * 150
    (root / "gff").write_text(gff)
    (root / "R").write_text(">chr\n" + bases + "\n")
    (root / "S").write_text(">chr\n" + bases + "CC\n")
    (root / "refs.tsv").write_text(
        "taxon\tgenome\tgff\tcds\tpep\treference_role\nR\tR\tgff\tcds\tpep\tanchor\nS\tS\tgff\tcds\tpep\tanchor\n"
    )
    (root / "samples.tsv").write_text(
        "taxon\tcds\tpep\tassembler_parent_map\tsource_kind\n"
        + "".join(f"{t}\tcds\tpep\tparents\ttranscriptome\n" for t in "ABCDE")
    )
    (root / "groups.tsv").write_text(
        "orthogroup\ttaxon\tprotein_id\n"
        + "".join(
            f"OG{i // 2 + 1}\t{t}\t{t}__t{i}\n" for t in "ABCDE" for i in range(4)
        )
    )


def _prepare(root):
    _fixture(root)
    return twig(
        f"prepare -i {root}/samples.tsv -e {root}/refs.tsv --skip-mapping -g {root}/groups.tsv --batches 2 -o {root}/PREP"
    )


def test_multi_prepare(tmp_path):
    assert _prepare(tmp_path) == 0
    data = json.loads((tmp_path / "PREP/prepare.json").read_text())
    assert set(data["samples"]) == set("ABCDE")
    assert "external_reference" not in data
    assert set(data["reference_targets"]) == {"R", "S"}
    assert all(r["id_links"]["linked"] == 4 for r in data["reference_targets"].values())
    assert all(
        r["id_links"]["phase_check"]["flagged"] == 0
        for r in data["reference_targets"].values()
    )


@pytest.fixture
def phase_messages():
    messages = []
    sink = logger.add(messages.append, level="WARNING", format="{message}")
    try:
        yield messages
    finally:
        logger.remove(sink)


def test_reference_phase_preflight(tmp_path, monkeypatch, phase_messages):
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    # A split codon with a 1/2 swap leaves the spliced CDS and PEP intact.
    gff = Path("gff")
    text = gff.read_text().replace(
        "CDS\t151\t666\t.\t+\t0\tParent=t0",
        "CDS\t151\t154\t.\t+\t0\tParent=t0\nchr\t.\tCDS\t155\t666\t.\t+\t1\tParent=t0",
    )
    gff.write_text(text + "chr\t.\tCDS\t9\t19\t.\t+\t.\tParent=unused\n")
    original = digest_file(gff)
    assert (
        twig("prepare -i samples.tsv -e refs.tsv --skip-mapping -g groups.tsv -o PREP")
        == 0
    )
    err = "".join(phase_messages)
    phase_messages.clear()
    assert "R: GFF CDS phase check failed for 1/4" in err
    assert "S: GFF CDS phase check failed for 1/4" in err
    assert "observed 1, expected 2" in err and "block copy assignments" in err
    targets = json.loads(Path("PREP/prepare.json").read_text())["reference_targets"]
    ids = targets["R"]["id_links"]
    assert ids["linked"] == 4
    assert ids["phase_check"]["by_status"] == {
        "consistent": 3,
        "possible_codon_offset": 1,
    }
    table = Path("PREP") / ids["path"]
    with table.open() as stream:
        first = next(csv.DictReader(stream, delimiter="\t"))
    assert first["status"] == "linked_annotation"
    assert first["phase_status"] == "possible_codon_offset"
    assert (first["phase_line"], first["phase_observed"], first["phase_expected"]) == (
        "3",
        "1",
        "2",
    )
    models, *_ = _catalog(
        dict(gff=gff, genome=Path("R"), cds=Path("cds"), pep=Path("pep"))
    )
    assert models["t0"]["translation"] == models["t0"]["extraction"] == "consistent"
    assert models["t0"]["status"] == "reference_qc_issue"

    # An older PREP has only the original four ID columns and no phase counts.
    del ids["phase_check"]
    table.write_text(
        "".join(
            "\t".join(line.split("\t")[:4]) + "\n"
            for line in table.read_text().splitlines()
        )
    )
    ids["sha256"] = digest_file(table)
    _check_prepared_phases(Path("PREP"), targets)
    err = "".join(phase_messages)
    assert err.count("phase check failed for 1/4") == 2
    assert "Run twig graft again" in err and "reference-id-links.S.tsv" in err
    assert digest_file(gff) == original and digest_file(table) == ids["sha256"]
    gff.write_text(text)
    with pytest.raises(TwigError, match="checksum failed"):
        _check_prepared_phases(Path("PREP"), targets)


def test_reference_phase_order_and_failure(tmp_path, monkeypatch, phase_messages):
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    # t0 is a reverse-strand partial CDS. The first 5 bases include one
    # initial phase base, leaving 4 coding bases and a required phase of 2.
    gff = Path("gff")
    gff.write_text(
        "chr\t.\tCDS\t1\t6\t.\t-\t2\tParent=t0\n"
        "chr\t.\tCDS\t8\t12\t.\t-\t1\tParent=t0\n"
        "chr\t.\tCDS\t20\t24\t.\t-\t2\tParent=t1\n"
        "chr\t.\tCDS\t30\t34\t.\t-\t0\tParent=t1\n"
        "chr\t.\tCDS\t40\t46\t.\t+\t.\tParent=t2\n"
        "chr\t.\tCDS\t50\t53\t.\t+\t0\tParent=t3\n"
        "chr\t.\tCDS\t60\t63\t.\t+\t1\tParent=t3\n"
        "chr\t.\tCDS\t70\t73\t.\t+\t1\tParent=t3\n"
    )
    Path("samples.tsv").write_text(
        "taxon\tcds\tpep\tgenome\tgff\treference_role\nA\tcds\tpep\tR\tgff\tanchor\n"
    )
    assert twig("prepare -i samples.tsv -o PREP") == 0
    with Path("PREP/reference-id-links.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [row["phase_status"] for row in rows] == [
        "consistent",
        "possible_codon_offset",
        "missing_or_invalid",
        "inconsistent",
    ]
    assert rows[1]["phase_line"] == "3"
    gff.write_text(gff.read_text().replace("-\t2\tParent=t0", "-\t0\tParent=t0"))
    assert twig("prepare -i samples.tsv -o bad") == 1
    assert "A: GFF CDS phase check failed for 4/4" in "".join(phase_messages)
    assert not Path("bad").exists()


@pytest.mark.skipif(
    not all(shutil.which(name) for name in ["minimap2", "diamond"]),
    reason="needs minimap2 and DIAMOND",
)
def test_real_map(tmp_path):
    assert _prepare(tmp_path) == 0
    command = f"prepare --prepared {tmp_path}/PREP -o {tmp_path}/REFS"
    assert twig(command) == 0
    files = tmp_path / "REFS/families"
    rows = json.loads((files / "OG1.json").read_text())["records"]
    assert {r["copy"] for r in rows.values()} == {"R:g0", "R:g1"}
    assert all(r["protect"] for r in rows.values())
    assert twig(command + " --resume") == 0
    (files / "OG1.json").write_text("{}")
    assert twig(command + " --resume") == 1


def test_targets_and_invalid_manifests(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    refs = Path("refs.tsv")
    samples = Path("samples.tsv")
    original = refs.read_text()
    refs.write_text(original.replace("anchor", "bad"))
    assert twig("prepare -i samples.tsv -e refs.tsv -o invalid") == 1
    refs.write_text(original.replace("S\tS", "S\tR"))
    assert twig("prepare -i samples.tsv -e refs.tsv -o repeated") == 1
    refs.write_text(original)
    samples.write_text(
        "taxon\tgenome\tgff\tcds\tpep\treference_role\tsource_kind\nR\tR\tgff\tcds\tpep\tanchor\tgenome\nA\t\t\tcds\tpep\t\ttranscriptome\n"
    )
    assert twig("prepare -i samples.tsv -e refs.tsv -o duplicate") == 1
    assert twig("prepare -i samples.tsv -o mixed") == 0
    meta = json.loads(Path("mixed/prepare.json").read_text())
    assert meta["reference_targets"]["R"]["study"] and "R" in meta["samples"]
    assert "external_reference" not in meta


def test_conservative_calls_and_flanks():
    targets = {t: dict(role="supplemental" if t == "C" else "anchor") for t in "ABC"}
    links = {
        (t, t.lower(), u): (u.lower(), 0) for t, u in product("ABC", repeat=2) if t != u
    }

    def call(
        a="concordant_unique", b="concordant_unique", c="concordant_unique", gene="c"
    ):
        row = dict(
            placements={
                t: dict(disposition=status, gene=g)
                for t, status, g in zip("ABC", [a, b, c], ["a", "b", gene])
            }
        )
        _call(row, targets, links)
        return row

    assert call()["support"] == "anchors"
    assert call(gene="wrong")["support"] == "anchors"
    assert call(b="competing_protein_loci")["support"] == "supplemented"
    assert call(b="no_eligible_protein")["copy"] == ""
    assert call(a="native_target")["votes"] == {"B": "b"}
    assert not call(a="multi_gene_span")["copy"]
    assert not call(b="genome_protein_disagree")["copy"]
    assert not call(a="competing_protein_loci", b="competing_protein_loci")["copy"]
    assert (
        call("protein_only_or_ambiguous_genome", "protein_only_or_ambiguous_genome")[
            "support"
        ]
        == "supplemented"
    )
    for t in "AB":
        targets[t]["metadata"] = {
            "assembly_identity": dict(
                biological_taxon="R", individual="one", haplotype=t
            )
        }
    assert call(c="no_eligible_protein")["copy"] == ""
    links["A", "a", "B"] = ("x", 0)
    assert call()["support"] == "review"
    left = {str(i): ["a", i] for i in range(3)}
    right = {k: ["b", 2 - i] for i, k in enumerate(left)}
    result = list(_brackets({k: k for k in left}, left, right))
    assert result == [("0", "0", 0), ("1", "1", 2), ("2", "2", 0)]


def test_protect_without_merging_or_weakening_masks():
    def row(parent, gene):
        return dict(
            taxon="A",
            parent_type="assembler",
            contig="",
            parent=parent,
            flags=[],
            votes={"R": gene},
            copy="",
            support="single_anchor",
        )

    rows = {"p": row("a", "g"), "q": row("a", "h"), "r": row("b", "g")}
    _protect(rows)
    assert rows["p"]["protect"] != rows["q"]["protect"]
    assert not rows["r"]["protect"]
    rows["p"]["placements"] = {"R": {"query_blocks": [[1, 4]]}}
    report = dict(
        masked=[(6, 12), (21, 30)],
        fragment_review=[
            dict(applied=True, proposed_mask=[6, 12], reason="independent_skips")
        ],
    )
    _protect_mapped_codons(report, rows["p"], 33, 2)
    assert report["masked"] == [(21, 30)]
    assert not report["fragment_review"][0]["applied"]
    assert "shared_target_across_parents" in rows["r"]["flags"]
    for r in rows.values():
        r.update(copy="R:g", parent_type="gff", parent="b", contig="chr")
    _combine(rows, {"p": "one", "q": "two"})
    assert rows["p"]["copy"] != rows["q"]["copy"]
    assert rows["r"]["copy"] == ""


def test_native_only_splitting(tmp_path):
    import gzip

    from twig.seqlab.locus_evidence import _freeze
    from twig.utils.provenance_schema import digest_file

    root = tmp_path / "neighborhoods"
    root.mkdir()
    fasta = tmp_path / "in.fa"
    names = [f"{t}__g{i}" for i in (1, 2) for t in "ABC"] + ["D__g1"]
    fasta.write_text("".join(f">{p}\nATG\n" for p in names))
    with gzip.open(root / "loci.tsv.gz", "wt") as stream:
        stream.write("taxon\tfamily\tproteins\n")
        for pid in names:
            stream.write(f"{pid[0]}\tOG1\t{pid}\n")
    for file, pairs in [
        ("conserved-pairs", [(1, 2), (1, 3), (4, 5), (4, 6)]),
        ("candidate-paralogs", [(1, 5)]),
    ]:
        with gzip.open(root / f"{file}.tsv.gz", "wt") as stream:
            stream.write("family\tleft_locus\tright_locus\n")
            for a, b in pairs:
                stream.write(f"OG1\t{a}\t{b}\n")
    meta = {
        "format": "twig-neighborhoods-v1",
        "hashes": {p.name: digest_file(p) for p in root.iterdir()},
    }
    (tmp_path / "prepare.json").write_text(json.dumps(dict(neighborhoods=meta)))
    (tmp_path / "aligned").mkdir()
    inputs, receipt = _freeze(
        tmp_path / "aligned", tmp_path, {"OG1": (fasta, None)}, {}, None, True
    )
    assert set(inputs) == {"OG1.1", "OG1.2"}
    assert all("D__g1" not in p.read_text() for p, _ in inputs.values())
    assert not receipt["reference_map"]
    assert (
        "D__g1" in (tmp_path / "aligned/locus-inputs/copy-assignments.tsv").read_text()
    )


@pytest.mark.skipif(
    not all(
        shutil.which(name)
        for name in ["minimap2", "diamond", "mafft", "macse", "trimal"]
    ),
    reason="needs alignment tools",
)
def test_slurm_resume_split_review(tmp_path, monkeypatch):
    from twig.review.live import _family

    monkeypatch.chdir(tmp_path)
    assert _prepare(tmp_path) == 0
    assert twig("prepare --prepared PREP -o MAP --slurm-init cpus-per-task=2") == 0
    assert (tmp_path / "MAP/logs").is_dir()
    assert "twig prepare -o" in Path("MAP/prepare.sbatch").read_text()
    assert twig("prepare -o MAP --batch 0") == 0
    assert twig("prepare -o MAP --finalize") == 1
    assert not Path("MAP/map.json").exists()
    assert twig("prepare -o MAP --batch 0") == 0
    assert twig("prepare -o MAP --batch 1") == 0
    assert Path("MAP/map.json").is_file()
    assert twig("prepare -o MAP --finalize") == 0
    assert (
        twig(
            "align -i PREP --groups OG1 --reference-map MAP --split-copies -o COPIES --slurm-init"
        )
        == 0
    )
    assert twig("align -o COPIES --batch 0 --workers 2") == 0
    assert twig("align -o COPIES --finalize") == 0
    assert Path("COPIES/families.tsv").read_text().count("completed") == 2
    record, _ = _family(
        Path("COPIES").resolve(), "OG1.1", {"min_samples": 1}, terminal_detail=True
    )
    assert record["locus_evidence"]["parent"] == "OG1"
    assert len(record["seqs"]) == 5
    assert (
        twig("locus-revise --reference-baseline COPIES --reference-map MAP -o REVISED")
        == 0
    )
    assert len(Path("REVISED/projected-placements.tsv").read_text().splitlines()) == 21
    assert (
        twig("align -i PREP --groups OG1 --reference-map MAP -o FULL --workers 1") == 0
    )
    assert (
        twig(
            "align -i PREP --groups OG1 --reference-map MAP -o FULL --workers 1 --resume"
        )
        == 0
    )
    assert "eligible\t10\t10" in Path("FULL/families.tsv").read_text()
    assert twig("align -i PREP --groups OG1 -o FULL --workers 1 --resume") == 1
    if shutil.which("iqtree2"):
        assert (
            twig(
                "tree-infer -i COPIES -o TREES --model JC --bootstrap 0 --workers 1 --threads 1"
            )
            == 0
        )
        assert Path("TREES/trees.tsv").read_text().count("\tcompleted\t") == 2


@pytest.mark.skipif(
    not all(shutil.which(name) for name in ["minimap2", "diamond", "mcl"]),
    reason="needs DIAMOND, minimap2 and MCL",
)
def test_projected_refinement(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    assert twig("diamond-pw -i samples.tsv -o HITS --threads 1") == 0
    assert twig("families -i HITS -o FAMS") == 0
    assert (
        twig(
            "prepare -i samples.tsv -e refs.tsv --skip-mapping -g FAMS/memberships.tsv --batches 1 -o PREP"
        )
        == 0
    )
    assert twig("prepare --prepared PREP -o MAP") == 0
    assert (
        twig("families-refine -i PREP -o REPORT --reference-map MAP --inflation 1.4")
        == 0
    )
    assert len(Path("REPORT/projected-copies.tsv").read_text().splitlines()) == 9


@pytest.mark.skipif(
    not all(shutil.which(name) for name in ["minimap2", "diamond", "mafft", "trimal"]),
    reason="needs mapping and alignment tools",
)
def test_mixed_targets_calibration_and_integrity(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    Path("samples.tsv").write_text(
        "taxon\tcds\tpep\tgenome\tgff\treference_role\tsource_kind\tassembler_parent_map\n"
        "A\tcds\tpep\tR\tgff\tanchor\tgenome\t\n"
        + "".join(f"{s}\tcds\tpep\t\t\t\ttranscriptome\tparents\n" for s in "BCDE")
    )
    Path("refs.tsv").write_text(
        "taxon\tcds\tpep\tgenome\tgff\treference_role\nZ\tcds\tpep\tS\tgff\tanchor\n"
    )
    assert (
        twig(
            "prepare -i samples.tsv -e refs.tsv --skip-mapping -g groups.tsv --batches 2 -o PREP"
        )
        == 0
    )
    assert twig("prepare --prepared PREP -o MAP --group-range 1:1") == 0
    rows = json.loads(Path("MAP/families/OG1.json").read_text())["records"]
    assert rows["A__t1"]["placements"]["A"]["disposition"] == "native_target"
    assert rows["A__t1"]["votes"] == {"Z": "g1"}
    assert rows["A__t1"]["copy"] == rows["B__t1"]["copy"]
    assert rows["B__t1"]["placements"]["Z"]["query_blocks"]
    assert (
        twig(
            "align-calibrate -i PREP --groups OG1 -o CAL --reference-map MAP --workers 1 --vary align-pre.min-homology-coverage=2,3"
        )
        == 0
    )
    assert "locus_evidence" in json.loads(Path("CAL/calibration.json").read_text())
    assert twig("align -i PREP --reference-map MAP --groups OG2 -o MISSING") == 1
    Path("MAP/families/OG1.json").write_text("{}")
    assert twig("align -i PREP --reference-map MAP --groups OG1 -o INVALID") == 1


@pytest.mark.skipif(
    not all(
        shutil.which(name)
        for name in ["minimap2", "diamond", "mafft", "macse", "trimal"]
    ),
    reason="requires mapping and alignment tools",
)
def test_core_first_project(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert _prepare(tmp_path) == 0
    assert twig("prepare --prepared PREP --map-groups OG1 -o MAP") == 0
    table = Path("MAP/index/relationships.tsv")
    assert "reciprocal" in table.read_text()
    command = "align -i PREP --groups OG1 --reference-map MAP --split-copies --core-first --workers 1 "
    assert twig(command + "-o INVALID --add-after-core missing") == 1
    assert twig(command + "-o TEST --add-after-core E") == 0
    audit = Path("TEST/core-audit.tsv")
    assert audit.is_symlink()
    before = audit.read_bytes()
    with audit.open() as fh:
        records = list(csv.DictReader(fh, delimiter="\t"))
    assert len(records) == 10
    assert {r["placed_by"] for r in records} == {"backbone", "addfragments"}
    assert all(r["tree_eligible"] == "1" and r["low_coverage"] == "0" for r in records)
    assert twig(command + "-o TEST --add-after-core E --resume") == 0
    assert audit.read_bytes() == before
    assert twig(command + "-o TEST --add-after-core D --resume") == 1
    for g in ("OG1.1", "OG1.2"):
        folder = Path("TEST/twig-align") / g
        report = json.loads((folder / "aligned.nt.fa.engine.json").read_text())
        assert report["core_taxa"] == 4
        assert report["used"] == "core-first"
        assert [
            v["placed_by"]
            for k, v in report["placements"].items()
            if k.startswith("E__")
        ] == ["addfragments"]
    assert twig(command + "-o HELD --add-after-core C D E --slurm-init") == 0
    assert twig("align -o HELD --batch 0 --workers 1") == 0
    assert Path("HELD/families.tsv").read_text().count("rejected") == 2
    with Path("HELD/core-audit.tsv").open() as fh:
        rejected = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rejected) == 10
    assert all(
        r["placement_reason"] == "too_few_independent_core_taxa"
        and r["post_status"] == "family_rejected"
        and not r["post_coverage"]
        for r in rejected
    )
    table.write_text("modified")
    assert twig(command + "-o BROKEN") == 1


@pytest.mark.skipif(
    not all(shutil.which(name) for name in ["minimap2", "diamond"]),
    reason="requires mapping tools",
)
def test_missing_first_anchor_in_real_map(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    # Remove the second gene from the new first anchor. Retain both
    # flanking genes so annotation order identifies an empty interval.
    for name in ("cds", "pep"):
        lines = Path(name).read_text().splitlines(keepends=True)
        Path("M." + name).write_text("".join(lines[:2] + lines[4:]))
    Path("M.gff").write_text(
        "".join(
            line
            for line in Path("gff").read_text().splitlines(keepends=True)
            if "t1" not in line
        )
    )
    Path("M").write_text(Path("R").read_text() + "GG")
    with Path("refs.tsv").open("a") as stream:
        stream.write("M\tM\tM.gff\tM.cds\tM.pep\tanchor\n")
    assert (
        twig("prepare -i samples.tsv -e refs.tsv --skip-mapping -g groups.tsv -o PREP")
        == 0
    )
    assert twig("prepare --prepared PREP --map-groups OG1 -o MAP") == 0
    rows = json.loads(Path("MAP/families/OG1.json").read_text())["records"]
    assert rows["A__t1"]["copy_loci"] == {"R": "g1", "S": "g1"}
    assert rows["A__t1"]["support"] == "anchors"
    assert "empty_interval:M" in rows["A__t1"]["flags"]
    assert rows["A__t0"]["copy_loci"] == {"M": "g0", "R": "g0", "S": "g0"}
    assert all(r["protect"] for r in rows.values())


def test_ordered_gene_preflight(tmp_path, monkeypatch):
    """Reject an unsafe reference before building any downstream indexes."""
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    gene = "chr\tDDBJ\tgene\t151\t300\t.\t+\t.\tID=g0;is_ordered=true\n"
    path = Path("gff")
    path.write_text(
        gene
        + gene.replace("151\t300", "400\t666").replace("\t+\t", "\t-\t")
        + path.read_text()
    )
    assert twig("prepare -i samples.tsv -e refs.tsv -o failed") == 1
    assert not Path("failed/prepare.json").exists()


@pytest.mark.skipif(
    not all(shutil.which(name) for name in ["minimap2", "diamond"]),
    reason="needs minimap2 and DIAMOND",
)
def test_ordered_gene_real_map(tmp_path, monkeypatch):
    """Keep disjoint CDS parts linked to one reference gene in the real index."""
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    path = Path("gff")
    # Insert a genomic gap between codons, retaining the original coding sequence.
    content = path.read_text().splitlines()
    end = int(content[0].split("\t")[4])
    for ix in range(len(content)):
        row = content[ix].split("\t")
        if ix >= 2:
            row[3] = str(int(row[3]) + 100)
        row[4] = str(int(row[4]) + 100)
        content[ix] = "\t".join(row)
    for ref in ("R", "S"):
        f = Path(ref)
        head, seq = f.read_text().splitlines()
        f.write_text(
            head + "\n" + seq[:300] + "GT" + "C" * 96 + "AG" + seq[300:] + "\n"
        )
    body = [
        "chr\tDDBJ\tgene\t151\t300\t.\t+\t.\tID=g0;is_ordered=true",
        f"chr\tDDBJ\tgene\t401\t{end + 100}\t.\t+\t.\tID=g0;is_ordered=true",
        content[0],
        "chr\tDDBJ\tCDS\t151\t300\t.\t+\t0\tID=c0;Parent=t0",
        f"chr\tDDBJ\tCDS\t401\t{end + 100}\t.\t+\t0\tID=c0;Parent=t0",
        *content[2:],
    ]
    path.write_text("\n".join(body) + "\n")
    original = path.read_bytes()
    assert (
        twig(
            "prepare -i samples.tsv -e refs.tsv --skip-mapping -g groups.tsv --batches 2 -o PREP"
        )
        == 0
    )
    refs = json.loads(Path("PREP/prepare.json").read_text())["reference_targets"]
    assert all(
        r["id_links"]["multipart_genes"] == 1 and r["id_links"]["linked"] == 4
        for r in refs.values()
    )
    assert twig("prepare --prepared PREP -o MAP") == 0
    from twig.locus.reference_index import _models

    for name in ("R", "S"):
        models, _, exons, order = _models(Path("MAP/index") / name)
        assert models["t0"]["status"] == "verified"
        assert exons["t0"] == [[150, 300], [400, end + 100]]
        assert len(order) == 4 and order["g0"] == ["chr", 0]
    assert path.read_bytes() == original


requires_mapping = pytest.mark.skipif(
    not all(shutil.which(name) for name in ["minimap2", "diamond"]),
    reason="needs minimap2 and DIAMOND",
)


@requires_mapping
def test_integrated_mapping_local_batch_and_added_targets(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    command = "prepare -i samples.tsv -g groups.tsv --batches 2 "
    assert twig(command + "-e refs.tsv -o AUTO --workers 2") == 0
    auto = Path("AUTO/reference-map")
    before = digest_file(Path("AUTO/prepare.json"))
    assert twig("prepare -o AUTO --resume") == 0
    assert digest_file(Path("AUTO/prepare.json")) == before
    import subprocess

    assert twig(command + "-e refs.tsv -o BATCH --slurm-scripts jobs --slurm-init") == 0
    assert not Path("BATCH").exists()
    subprocess.run(["bash", "jobs/prepare.sbatch"], check=True)
    assert not Path("BATCH/reference-map/map.json").exists()
    assert twig("align -i BATCH -o TOO_EARLY --slurm-init") == 1
    assert not Path("TOO_EARLY").exists()
    for task in ("--batch 1", "--batch 1", "--batch 0", "--finalize"):
        assert twig("prepare -o BATCH " + task) == 0
    subprocess.run(["bash", "jobs/verify.sbatch"], check=True)
    assert twig(command + "-o LATER") == 0
    before = digest_file(Path("LATER/prepare.json"))
    assert twig("prepare --prepared LATER -e refs.tsv -o ADDED") == 0
    assert twig("prepare -o ADDED --resume") == 0
    assert digest_file(Path("LATER/prepare.json")) == before
    for output in [Path("ADDED"), Path("BATCH/reference-map")]:
        for part in ["assignments.tsv", "families/OG1.json", "families/OG2.json"]:
            assert (output / part).read_bytes() == (auto / part).read_bytes()
    assert twig("align -i AUTO -o FULL --slurm-init") == 0
    assert twig("align -i AUTO -o SPLIT --split-copies --slurm-init") == 0
    for name, n in [("FULL", 2), ("SPLIT", 4)]:
        sig = json.loads(Path(name, "run.json").read_text())["signature"]
        assert len(sig["groups"]) == n
        assert sig["locus_evidence"]["reference_map"]["sha256"] == digest_file(
            auto / "map.json"
        )
    (auto / "families/OG1.json").write_text("{}")
    assert twig("align -i AUTO -o STALE --slurm-init") == 1


@requires_mapping
@pytest.mark.skipif(
    not all(shutil.which(name) for name in ["mafft", "macse", "trimal"]),
    reason="needs alignment tools",
)
def test_calibration_replays_each_filter(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _fixture(tmp_path)
    assert twig("prepare -i samples.tsv -e refs.tsv -g groups.tsv -o PREP") == 0
    assert twig("align-calibrate -i PREP --groups OG1 -o CAL --workers 1") == 0
    with Path("CAL/comparison.tsv").open() as stream:
        rows = {row["setting"]: row for row in csv.DictReader(stream, delimiter="\t")}
    best = json.loads(Path("CAL/recommendation.json").read_text())["by_filter"]
    assert set(best) == {"trimal", "adaptive", "local"}
    assert len(rows) == 20
    assert sum("align-cds" not in r["reused_stages"] for r in rows.values()) == 4
    for mode, winner in best.items():
        profile = Path("CAL") / winner["preferred_profile"]
        row = rows[profile.stem]
        assert (
            twig(
                f"align -i PREP --groups OG1 -o {mode} --workers 1 --settings {profile}"
            )
            == 0
        )
        post = Path(mode, "twig-post/OG1")
        for kind in ("nt", "aa"):
            assert digest_file(post / f"filtered.{kind}.fa") == row[f"{kind}_sha256"]

        # Verify the position of every retained base as well as both exports.
        def evidence(prefix):
            (manifest,) = prefix.glob("filtered.provenance/*/manifest.json")
            return [
                (a["role"], a["sha256"])
                for a in json.loads(manifest.read_text())["artifacts"]
                if a["role"]
                in {"input", "edge_trim", "trimal", "local_homology", "final_export"}
            ]

        trial = Path("CAL", "OG1", profile.stem)
        if (trial / "filtered.nt.fa").is_symlink():
            trial = (trial / "filtered.nt.fa").resolve().parent
        assert evidence(post) == evidence(trial)
        assert row["coverage"] == "eligible"
        assert "eligible" in Path(mode, "families.tsv").read_text()
        if mode == "adaptive":
            assert row["reused_configured"]
            assert (
                json.loads((post / "filtered.adaptive.json").read_text())["selected"]
                == row["adaptive_choice"]
            )
    # Compare standalone commands to the corresponding default project profile.
    assert (
        twig(
            "align-pre -i PREP/orthogroups/OG1/input.cds.fa --prepared PREP --trim-method homolog-blocks --fragment-policy reviewed --locus-evidence CAL/locus-inputs/OG1/evidence.json --isoform-parent-map PREP/orthogroups/OG1/isoform-parents.tsv -o single.fa"
        )
        == 0
    )
    assert (
        twig(
            "align-cds -i single.fa --pre-evidence single.fa.homolog-blocks.json -o single.aln.fa"
        )
        == 0
    )
    assert twig("align-post -i single.aln.fa -o direct") == 0
    trial = Path("CAL/OG1/profile-01")
    for left, right in [
        ("single.fa", "pre.nt.fa"),
        ("single.aln.fa", "aligned.nt.fa"),
        ("direct.nt.fa", "filtered.nt.fa"),
        ("direct.aa.fa", "filtered.aa.fa"),
    ]:
        assert Path(left).read_bytes() == (trial / right).read_bytes()
    assert twig("locus-revise --reference-baseline trimal -o REPORT") == 0
    assert Path("REPORT/projected-placements.tsv").is_file()


@pytest.mark.parametrize("seed", [27031, 86029, 90611, 101473])
def test_independent_placement_controls(tmp_path, seed):
    """Separate protection, representative ranking and trimming on unseen inputs."""
    from twig.seqlab.align_pre import filter_sequences
    from twig.locus.annotation import _unique_fasta

    # Two true loci and an overextended alternative for the first locus.
    # Both loci share an assembler parent. Feed verified placements directly
    # to isolate downstream effects from search sensitivity.
    rng = random.Random(seed)
    first, extra, second = ["A__" + p for p in ("canonical", "extended", "paralog")]
    codons = ["GAC", "TTT", "AGC", "AAC", "CAA", "TTC", "AGT", "GCC", "GTT", "CGC"]
    known = "".join(rng.choices(codons, k=52))
    sequences = {
        first: known,
        extra: known + "CAA" * 6,
        second: "".join(rng.choices(codons, k=54)),
    }
    src = tmp_path / "inputs.fa"
    src.write_text("".join(f">{k}\n{v}\n" for k, v in sequences.items()))
    parents = tmp_path / "parents.tsv"
    parents.write_text(
        "protein_id\ttaxon\tcontig\tgene_id\tparent_type\n"
        + "".join(f"{p}\tA\t\tshared\tassembler\n" for p in sequences)
    )
    for protected, ranked, expected in (
        (False, False, {extra}),
        (False, True, {first}),
        (True, False, {extra, second}),
        (True, True, {first, second}),
    ):
        records = {
            key: dict(
                taxon="A",
                parent_type="assembler",
                parent="shared",
                contig="",
                rank=int(ranked and key == first),
                flags=[],
                support="single_anchor",
                votes={"R": "Q" if key == second else "P"},
                copy="",
                protect="",
            )
            for key in sequences
        }
        if protected:
            _protect(records)
        out = tmp_path / f"{protected}-{ranked}.fa"
        filter_sequences(
            src,
            out,
            "__",
            [0],
            "",
            None,
            None,
            3,
            1,
            use_trim_info=False,
            parent_map=parents,
            locus_records=records if protected or ranked else None,
        )
        assert {n for n, _ in _unique_fasta(out)} == expected
    # A real mask at the added end and a false positive within the true CDS.
    for status in ("review", "single_anchor"):
        report = {"masked": [(30, 42), (156, 174)], "retained": True}
        row = dict(
            support=status,
            votes={"R": "P"},
            placements={"R": {"query_blocks": [[0, 52]]}},
            flags=[],
        )
        _protect_mapped_codons(report, row, len(sequences[extra]), 3)
        assert report["masked"] == (
            [(156, 174)] if status == "single_anchor" else [(30, 42), (156, 174)]
        )
