"""Check transcript copy switches, RNA linkage and opt-in review handoff."""

import gzip
import json
import random
import shutil
from pathlib import Path

import pytest

from twig.cli.main import main as twig
from twig.locus.annotation import _translate
from twig.locus.rna_evidence import _case, _libraries, _scan, _weak_context
from twig.locus.rna_revision import _assess
from twig.locus.transcript_review import _rows
from twig.seqlab.copy_switch import _screen
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def _copies():
    rng = random.Random(23)
    codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "CT"]
    seq = rng.choices(codons, k=240)
    other = [rng.choice(codons) if i % 4 == 0 else codon for i, codon in enumerate(seq)]
    a, b = ["ATG" + "".join(s) + "TAA" for s in (seq, other)]
    return a, b, b[:180] + a[180:]


def _data():
    a, b, mixed = _copies()
    seqs = {f"{t}__t{i}": s for t in "ABCDE" for i, s in enumerate([a, b])}
    seqs["A__t0"] = mixed
    seqs["A__t2"] = a[:450]
    records = {
        p: dict(
            taxon=p[0],
            copy="Y" if p.endswith("1") else "X",
            rank=2,
            parent_type="assembler",
            support="supported",
        )
        for p in seqs
    }
    return seqs, records


def _reads(tmp_path, paths):
    files = [tmp_path / "1.fq.gz", tmp_path / "2.fq"]
    with gzip.open(files[0], "w") as one, files[1].open("wb") as two:
        for i, s in enumerate(paths):
            for start in range(80, 92):
                for m, stream in enumerate((one, two), 1):
                    read = (
                        s[start : start + 150]
                        if m == 1
                        else s[start + 50 : start + 200].translate(
                            str.maketrans("ACGT", "TGCA")
                        )[::-1]
                    )
                    stream.write(
                        f"@{i}-{start}/{m}\n{read}\n+\n{'I' * len(read)}\n".encode()
                    )
    table = tmp_path / "rna.tsv"
    table.write_text("taxon\tlibrary\tr1\tr2\nA\tleaf\t1.fq.gz\t2.fq\n")
    return table


def test_screen():
    seqs, records = _data()
    assert {p: r["action"] for p, r in _screen(seqs, records, {}, {}).items()} == {
        "A__t0": "hold"
    }
    assert not _screen(seqs, records, {"source_kind": {"A": "genome"}}, {})
    assert not _screen(seqs, records, {}, {"taxon_map": {t: "shared" for t in "BCD"}})
    del records["A__t1"]
    assert _screen(seqs, records, {}, {})["A__t0"]["action"] == "review"


def _markers(extra=None):
    seqs, rows = _data()
    finding = _screen(seqs, rows, {}, {})["A__t0"]
    for p, seq in (extra or {}).items():
        seqs[p] = seq
        rows[p] = rows["A__t2"]
    # A long insertion in another sequence must not disrupt the query coordinates.
    seqs = {p: s[:180] + "-" * 60 + s[180:] for p, s in seqs.items()}
    return _case(
        seqs,
        {p: r["copy"] for p, r in rows.items()},
        {p: r["taxon"] for p, r in rows.items()},
        "A__t0",
        finding,
        [*(extra or {}), "A__t2"],
    )


@pytest.mark.parametrize(
    "indices,status",
    [
        ([0, 1], "likely_assembly_artifact"),
        ([1], "insufficient_linkage"),
        ([0, 1, 2], "junction_supported_review"),
    ],
)
def test_evidence(tmp_path, indices, status):
    paths = _copies()
    manifest = _reads(tmp_path, [paths[i] for i in indices])
    libs = _libraries(manifest, ["A"])["A"]
    observed = _scan(("A", libs, {"A__t0": _markers()}))
    assert observed[0]["r1_sha256"] == digest_file(tmp_path / "1.fq.gz")
    assert observed[0]["r2_sha256"] == digest_file(tmp_path / "2.fq")
    row = dict(protein_id="A__t0")
    _assess(row, observed)
    assert row["assessment"] == status
    assert row.get("replacement") == ("A__t2" if len(indices) == 2 else None)


def test_bad_libraries(tmp_path):
    manifest = _reads(tmp_path, [_copies()[0]])
    with pytest.raises(TwigError, match="Unknown sample"):
        _libraries(manifest, ["B"])
    libs = _libraries(manifest, ["A"])["A"]
    (tmp_path / "2.fq").write_text("@wrong/2\nACGT\n+\nIIII\n")
    with pytest.raises(TwigError, match="Unpaired"):
        _scan(("A", libs, {"A__t0": _markers()}))
    manifest.write_text(manifest.read_text() + "A\tflower\t1.fq.gz\t2.fq\n")
    with pytest.raises(TwigError, match="Reused"):
        _libraries(manifest, ["A"])


def _study():
    a, b, mixed = _copies()
    for name, paths in (("ref", [a, b]), ("test", [mixed, b, a[:450]])):
        Path(name + ".cds").write_text(
            "".join(f">t{i}\n{s}\n" for i, s in enumerate(paths))
        )
        Path(name + ".pep").write_text(
            "".join(
                f">t{i}\n{_translate(s).rstrip('*')}\n" for i, s in enumerate(paths)
            )
        )
        Path(name + ".parents").write_text(
            "protein_id\tparent_id\n"
            + "".join(f"t{i}\tgene{i % 2}\n" for i in range(len(paths)))
        )
    Path("samples.tsv").write_text(
        "taxon\tcds\tpep\tassembler_parent_map\tsource_kind\n"
        + "".join(
            f"{t}\t{kind}.cds\t{kind}.pep\t{kind}.parents\ttranscriptome\n"
            for t, kind in zip("ABCDE", ["test"] + ["ref"] * 4)
        )
    )
    Path("groups.tsv").write_text(
        "orthogroup\ttaxon\tprotein_id\n"
        + "".join(f"OG1\t{p[0]}\t{p}\n" for p in _data()[0])
    )
    genes = ""
    genome = "A" * 100
    for i, s in enumerate([a, b]):
        start = len(genome) + 1
        genome += s
        genes += f"chr\t.\tmRNA\t{start}\t{len(genome)}\t.\t+\t.\tID=t{i};Parent=g{i}\nchr\t.\tCDS\t{start}\t{len(genome)}\t.\t+\t0\tParent=t{i}\n"
        genome += "C" * 100
    Path("ref.gff").write_text(genes)
    Path("ref.fa").write_text(">chr\n" + genome + "\n")
    Path("ref2.fa").write_text(">chr\n" + genome + "TC\n")
    Path("refs.tsv").write_text(
        "taxon\tgenome\tgff\tcds\tpep\treference_role\nR\tref.fa\tref.gff\tref.cds\tref.pep\tanchor\nS\tref2.fa\tref.gff\tref.cds\tref.pep\tanchor\n"
    )


@pytest.mark.skipif(
    not all(
        shutil.which(tool)
        for tool in ("mafft", "diamond", "minimap2", "macse", "trimal")
    ),
    reason="requires family alignment tools",
)
def test_revise(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _study()
    assert twig("prepare -i samples.tsv -e refs.tsv -g groups.tsv -o PREP") == 0
    assert twig("reference-map -i PREP -o MAP") == 0
    assert (
        twig("align -i PREP -o ALIGNED --reference-map MAP --split-copies --workers 1")
        == 0
    )
    flags = list(_rows(Path("ALIGNED/locus-inputs/copy-switches.tsv")))
    assert len(flags) == 1 and flags[0]["action"] == "hold"
    g = flags[0]["orthogroup"]
    source = Path("ALIGNED") / "twig-post" / g / "filtered.nt.fa"
    assert "A__" not in source.read_text()
    _reads(tmp_path, _copies()[:2])
    saved = {p: digest_file(p) for p in Path("ALIGNED").rglob("*") if p.is_file()}
    command = (
        "locus-revise -i ALIGNED --rna-libraries rna.tsv --groups OG1 --workers 2 -o "
    )
    assert twig(command + "REVISED") == 0
    result = list(_rows(Path("REVISED/junctions.tsv")))[0]
    assert result["replacement"] == "A__t2" and result["trial"] == "proposed"
    receipt = json.loads(Path("REVISED/revision.json").read_text())
    assert receipt["trials"] == 1 and receipt["mask_policy"]["max_codons"] == 12
    assert result["mask_status"] == "replacement_preferred"
    # The opt-out must preserve the linkage assessment and isoform rescue.
    assert twig(command + "UNMASKED --no-rna-mask") == 0
    control = list(_rows(Path("UNMASKED/junctions.tsv")))[0]
    assert "mask_status" not in control
    assert control["assessment"] == result["assessment"]
    assert control["replacement"] == result["replacement"]
    assert json.loads(Path("UNMASKED/revision.json").read_text())["mask_policy"] is None
    assert (
        twig("review apply --align ALIGNED --reviews REVISED/proposals.tsv -o APPROVED")
        == 0
    )
    reviewed = Path(f"APPROVED/gene-trees/alignments/{g}.nt.fa").read_text()
    assert "A__t2" in reviewed and "A__t0" not in reviewed
    assert all(digest_file(p) == pin for p, pin in saved.items())
    Path("ALIGNED/locus-inputs/copy-switches.tsv").write_text("")
    assert twig(command + "CHANGED") == 1


def test_partial_and_conflicting_evidence():
    row = {"protein_id": "A__t0"}
    # Pooling tissues must not fabricate positive controls for either library.
    left = dict(counts={"LL": 100, "RR": 0}, starts={"LL": 10, "RR": 0, "A__t0": 0})
    right = dict(counts={"LL": 0, "RR": 100}, starts={"LL": 0, "RR": 10, "A__t0": 0})
    _assess(row, [left, right])
    assert row["assessment"] == "insufficient_linkage"
    both = dict(
        counts={"LL": 10, "RR": 30},
        starts={"LL": 5, "RR": 5, "A__t0": 0, "A__t2": 6, "A__t4": 6},
    )
    _assess(row, [both])
    assert "replacement" not in row and len(row["supported_alternatives"]) == 2
    left["counts"]["LR"] = 1
    other = {"protein_id": "A__t0"}
    _assess(other, [both, left])
    assert (
        other["assessment"] == "conflicting_links_review" and "replacement" not in other
    )


def test_relocated_manifest(tmp_path):
    from twig.seqlab.homolog_blocks import _reference_context

    local = tmp_path / "coverage" / "samples.tsv"
    local.parent.mkdir()
    local.write_text("taxon\tgenetic_code\nA\t11\n")
    meta = dict(
        sample_manifest=str(tmp_path / "missing.tsv"),
        sample_manifest_sha256=digest_file(local),
        samples={"A": {}},
    )
    assert _reference_context(meta, tmp_path)["A"]["genetic_code"] == "11"
    local.write_text("taxon\tgenetic_code\nA\t1\n")
    with pytest.raises(TwigError, match="checksum"):
        _reference_context(meta, tmp_path)


def test_identical_cds_counted_once(tmp_path):
    a, b, _ = _copies()
    manifest = _reads(tmp_path, [a, b])
    libs = _libraries(manifest, ["A"])["A"]
    # A distinct CDS with the same local window must still block a rescue.
    for duplicate in (True, False):
        case = _markers({"A__t4": a[:450] if duplicate else a[:453]})
        obs = _scan(("A", libs, {"A__t0": case}))
        row = {"protein_id": "A__t0"}
        _assess(row, obs)
        assert obs[0]["counts"]["A__t2"] == 12
        if duplicate:
            assert row["replacement"] == "A__t2"
            assert case["equivalent_alternatives"] == {"A__t2": ["A__t4"]}
            assert "A__t4" not in obs[0]["counts"]
        else:
            assert "replacement" not in row and not case["equivalent_alternatives"]
            assert len(row["supported_alternatives"]) == 2


def test_flank_quality():
    case = _markers()
    a, b, mixed = _copies()

    def weak(seq, quality):
        return _weak_context(case, [(1, 0, seq, quality)])

    qual = b"I" * len(a)
    assert not weak(mixed.encode(), qual)
    assert not weak((a[:180] + b[180:]).encode(), qual)
    # Corrupt just the non-marker context on one side of the switch.
    arm = case["sites"][1]
    seq = bytearray(mixed.encode())
    q = bytearray(qual)
    for i in range(arm - 36, arm - 6):
        if i not in case["sites"]:
            seq[i] = ord("A") if seq[i] != ord("A") else ord("C")
            q[i] = 33
    assert weak(bytes(seq), qual)
    assert not weak(bytes(seq), bytes(q))
    assert not _weak_context(case, [(1, arm - 8, seq[arm - 8 :], qual[arm - 8 :])])


@pytest.mark.parametrize(
    "weak,good,exact,expected",
    [
        (1, 0, 0, True),
        (2, 0, 0, False),
        (1, 1, 0, False),
        (0, 1, 0, False),
        (1, 0, 1, False),
    ],
)
def test_singleton_only(weak, good, exact, expected):
    row = {"protein_id": "A__t0"}
    control = dict(
        counts={"LL": 15, "RR": 15, "LR": good, "A__t0": exact},
        starts={"LL": 10, "RR": 10, "A__t0": exact, "A__t2": 3},
    )
    # Weak links must be aggregated across libraries, including reciprocal ones.
    obs = [control] + [
        dict(counts={}, starts={"LL": 0, "RR": 0, "A__t0": 0}, weak_links={k: 1})
        for k in ("LR", "RL")[:weak]
    ]
    _assess(row, obs)
    assert (row.get("replacement") == "A__t2") == expected
    assert sum(row["weak_links"].values()) == weak
