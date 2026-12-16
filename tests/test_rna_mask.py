"""Regression tests for the DE476 i9 switch and conservative RNA mask gates."""

import json
import random
from types import SimpleNamespace

import pytest

from twig.cli.main import main as twig
from twig.locus.rna_evidence import _case, _scan
from twig.locus.rna_mask import _candidate, _project, _span
from twig.locus.rna_revision import _assess, _trial
from twig.locus.transcript_review import _fasta, _save_fasta
from twig.seqlab.align_review import _rescue
from twig.utils.provenance_schema import digest_file

_PID = "DE476__i9"
_SITES = [582, 589, 628, 629, 631, 639, 681, 682]


def _de476(reverse=False):
    """Recreate the eight DE476 diagnostic alleles on a synthetic CDS."""
    template = random.Random(476).choices("ACGT", k=765)

    def path(alleles):
        seq = template.copy()
        for i, x in zip(_SITES, alleles):
            seq[i - 1] = x
        return "".join(seq)

    query = path("GGCGCTTG")
    own, other = path("GGATTGTG"), path("TTCGCTCA")
    panel = {_PID: query}
    labels = {_PID: "a"}
    for t in "BCE":
        for label, seq in zip("ab", (own, other)):
            panel[t + label] = seq
            labels[t + label] = label
    foreign = dict(copy="b", start=608, end=659)
    finding = (
        dict(left=foreign, right=dict(copy="a", start=657, end=765))
        if reverse
        else dict(left=dict(copy="a", start=353, end=620), right=foreign)
    )
    case = _case(panel, labels, {p: p[0] for p in panel}, _PID, finding, [], mask=True)
    return query, own, other, case


def _libraries(tmp_path, seqs):
    paths = [tmp_path / "1.fq", tmp_path / "2.fq"]
    for mate, path in enumerate(paths):
        with path.open("w") as f:
            for j, s in enumerate(seqs):
                for i in range(540, 552):
                    read = (
                        s[i : i + 150]
                        if not mate
                        else s[i + 50 : i + 200].translate(
                            str.maketrans("ACGT", "TGCA")
                        )[::-1]
                    )
                    f.write(f"@{j}-{i}/{mate + 1}\n{read}\n+\n{'I' * 150}\n")
    return {"leaf": paths}


@pytest.mark.parametrize("reverse", [True, False])
def test_de476_mask(tmp_path, reverse):
    query, own, other, case = _de476(reverse)
    libs = _libraries(tmp_path, [own, other])
    obs = _scan(("DE476", libs, {_PID: case}))
    row = dict(protein_id=_PID, action="review")
    _assess(row, obs, case["mask"])
    assert row["assessment"] == "likely_assembly_artifact"
    assert row["mask_sites"] == [628, 629, 631, 639]
    assert row["mask_anchors"] == [582, 589, 681, 682]
    assert row["mask_support"] == {"leaf": 12}
    assert row["mask_status"] == "supported"

    # Reproduce the 27-base shift into the 264-codon tree input and
    # exercise the real review reader, including both pinned snapshots.
    group = "OG5874.1"
    base = tmp_path / "twig-post" / group / "filtered.nt.fa"
    base.parent.mkdir(parents=True)
    seqs = {_PID: "-" * 27 + query, "B__i1": "-" * 27 + own}
    _save_fasta(base, seqs)
    pin = digest_file(base)
    rec = dict(
        source=base,
        retained=set(seqs),
        family=[group, "completed", "eligible", 2, 2, "unused", pin],
        files={str(base.relative_to(tmp_path)): pin},
        evidence={},
        copies=[[group, p, p[0], "retained", "retained"] for p in seqs],
    )
    root = tmp_path / "revision"
    proposal = _trial(
        root, SimpleNamespace(aligned=tmp_path), {}, group, None, rec, [], [row]
    )
    receipt = root / proposal["evidence"]
    old, new, _ = _rescue(receipt, {})
    assert digest_file(new) == proposal["alignment_sha256"]
    assert digest_file(old) == digest_file(base) == pin
    assert json.loads(receipt.read_text())["masks"][_PID]["mask_codons"] == [219, 222]
    s = seqs[_PID]
    assert _fasta(new) == {**seqs, _PID: s[:654] + "N" * 12 + s[666:]}


def test_no_projection():
    seq, _, _, case = _de476()
    mask = case["mask"]
    for bad in [
        seq + seq,
        "-" + seq + "--",
        seq[:630] + "---" + seq[630:],
        seq[579:684],
    ]:
        assert _project(bad, mask) is None
    word = mask["expected"]
    assert not _span(mask, [(1, 581, word, b"I" * 50 + b"!" + b"I" * 50)], 20)
    assert not _span(
        mask, [(1, 581, word[:60], b"I" * 60), (-1, 641, word[60:], b"I" * 41)], 20
    )


@pytest.mark.parametrize(
    "sites,alleles,status",
    [
        ([1, 3, 4, 6], "AACC", "unbounded"),
        ([1, 3, 4, 6, 7, 8], "AGCCAA", "ambiguous_flanks"),
        ([1, 3, 4, 6, 7, 8, 9], "AACACAA", "multiple_or_mixed_tracts"),
        ([1, 3, 4, 45, 49, 51], "AACCAA", "too_wide"),
    ],
)
def test_unresolved_tracts(sites, alleles, status):
    seq = list("T" * 60)
    for i, x in zip(sites, alleles):
        seq[i] = x
    assert (
        _candidate(
            "".join(seq), [(i, ("A", "C")) for i in sites], 0, dict(start=1, end=60)
        )["status"]
        == status
    )


@pytest.mark.parametrize(
    "action,starts,other,mixed,status",
    [
        ("hold", 8, 0, 0, "already_held"),
        ("review", 2, 0, 0, "insufficient_spans"),
        ("review", 8, 3, 0, "replacement_preferred"),
        ("review", 8, 0, 1, "not_artifact"),
    ],
)
def test_mask_gates(action, starts, other, mixed, status):
    row = dict(protein_id=_PID, action=action)
    obs = dict(
        counts={"LL": 10, "RR": 10, "LR": mixed},
        starts={"LL": 8, "RR": 8, _PID: 0, "alt": other},
        library="leaf",
        mask_haplotypes={"AT": starts},
    )
    # Spans from a tissue lacking one control cannot satisfy the threshold.
    flower = dict(
        obs,
        library="flower",
        starts={"LL": 10, "RR": 0, _PID: 0},
        counts={"LL": 10},
        mask_haplotypes={"AT": 10},
    )
    _assess(row, [obs, flower], _de476()[-1]["mask"])
    assert row["mask_status"] == status and "_mask" not in row


@pytest.mark.parametrize("flag", ["--rna-mask", "--no-rna-mask"])
def test_requires_libraries(tmp_path, flag):
    assert twig(f"locus-revise {flag} -i {tmp_path} -o {tmp_path}/out") == 1


def test_de157_internal_difference(tmp_path):
    """A supported SNP inside the hidden interval need not match the assembly."""
    _, own, other, case = _de476()
    variant = own[:629] + ("C" if own[629] != "C" else "A") + own[630:]
    mask = case["mask"]
    obs = _scan(("DE476", _libraries(tmp_path, [variant, other]), {_PID: case}))
    row = dict(protein_id=_PID, action="review")
    _assess(row, obs, mask)
    assert row["mask_status"] == "supported"
    assert row["mask_internal_differences"] == [630]
    assert row["mask_support"] == {"leaf": 12}
    for paths, status in [
        ({"AT": 2, "AG": 2}, "insufficient_spans"),
        ({"AT": 3, "AG": 3}, "conflicting_spans"),
    ]:
        row = dict(protein_id=_PID, action="review")
        _assess(row, [dict(obs[0], mask_haplotypes=paths)], mask)
        assert row["mask_status"] == status and "_mask" not in row


def test_mask_requires_exact_flanks_and_diagnostics():
    mask = _de476()[-1]["mask"]
    word = mask["expected"]
    read = (1, 581, word, b"I" * len(word))
    for site in (582, 604, 628, 631, 639, 651, 682):
        i = site - 582
        bad = bytearray(word)
        bad[i] = 65 if bad[i] != 65 else 67
        assert not _span(mask, [(1, 581, bytes(bad), read[3])], 20)
    assert not _span(mask, [read, (-1, 629, b"NCCC", b"IIII")], 20)
