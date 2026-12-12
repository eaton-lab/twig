import random

import pytest
from twig.review.phased import _compare_phase, _phase_candidates
from twig.seqlab.phases import _assemblies, _pool, _taxon_map
from twig.utils import TwigError


def test_distinct_namespaces_and_pooled_order(tmp_path):
    src = tmp_path / "samples.tsv"
    src.write_text(
        "sample\ttaxon\tindividual\thaplotype\nAH1\tA\tV\tH1\nB\tB\t\t\nAH2\tA\tV\tH2\n"
    )
    ids = _assemblies(src)
    assert set(_taxon_map(ids).values()) == {"A", "B"}
    source = dict(
        assemblies=ids,
        samples=[dict(taxon=k) for k in ids],
        hits=[dict(query=i, target=j) for i in range(3) for j in range(3)],
    )
    names, lens, blocks = _pool(source, list(ids), [[10], [20], [30]])
    assert (
        names == ["AH1", "AH2", "B"] and list(lens[0]) == [10, 30] and len(blocks) == 4
    )
    row = dict(kind="gff", gene="g", contig="x")
    pairs = list(_phase_candidates(ids, {n + "__p": row for n in ids}))
    assert len(pairs) == 1 and pairs[0]["samples"] == ["AH1", "AH2"]
    src.write_text(src.read_text().replace("\tH2", "\tH1"))
    with pytest.raises(TwigError, match="duplicate"):
        _assemblies(src)


def test_anchors():
    rng = random.Random(4)

    def seq(alphabet):
        return "".join(rng.choices(alphabet, k=600))

    a = {
        i: dict(aa=seq("ACDEFGHIKLMN"), strand="+", up=seq("ACGT"), down=seq("ACGT"))
        for i in (-1, 0, 1)
    }
    assert _compare_phase(a, a)["status"] == "paired_neighborhood"
    b = {**a, 0: dict(a[0], up=seq("ACGT"))}
    assert _compare_phase(a, b)["status"] == "flank_disagreement"
    assert _compare_phase(a, {0: a[0]})["status"] == "insufficient_evidence"


def test_phased_cli_roundtrip(tmp_path):
    import csv
    import json
    import shutil
    from twig.cli.main import main

    if not shutil.which("diamond"):
        pytest.skip("requires DIAMOND")
    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        "sample\ttaxon\tindividual\thaplotype\tpep\tcds\n"
        "AH1\tA\tV\tH1\tseq.fa\tseq.cds\n"
        "B\tB\t\t\tseq.fa\tseq.cds\n"
        "AH2\tA\tV\tH2\tseq.fa\tseq.cds\n"
    )
    codons = dict(
        zip(
            "ACDEFGHIKLMNPQRSTVWY",
            "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTT ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT".split(),
        )
    )
    pep = "M" + "".join(random.Random(42).choices(list(codons), k=120))
    (tmp_path / "seq.fa").write_text(f">id1\n{pep}\n")
    (tmp_path / "seq.cds").write_text(">id1\n" + "".join(codons[c] for c in pep) + "\n")
    hits, fam, prep = [tmp_path / name for name in ("hits", "families", "prep")]
    assert main(f"diamond-pw --samples {manifest} -o {hits} -j 1 -t 1") == 0
    search = json.loads((hits / "search.json").read_text())
    assert len(search["hits"]) == 9 and search["assemblies"] == _assemblies(manifest)
    # Exercise real hit blocks and graph generation without depending on local MCL.
    mcl = tmp_path / "fixture-mcl"
    mcl.write_text(
        "#!/usr/bin/env python3\nimport sys,pathlib\nif '--version' in sys.argv: print('fixture')\nelse: pathlib.Path(sys.argv[sys.argv.index('-o')+1]).write_text('begin\\n0 0 1 2 $\\n)\\n')\n"
    )
    mcl.chmod(0o700)
    assert main(f"families -s {hits} --scoring geometric-rbh --mcl {mcl} -o {fam}") == 0
    command = (
        f"prepare --samples {manifest} --groups {fam}/memberships.tsv --min-taxa 2"
    )
    assert main(f"{command} -o {prep}") == 0
    with (prep / "orthogroups/manifest.tsv").open() as stream:
        (row,) = csv.DictReader(stream, delimiter="\t")
    assert int(row["taxa"]) == 2
    assert (
        json.loads((prep / "prepare.json").read_text())["assemblies"]
        == search["assemblies"]
    )
    manifest.write_text(manifest.read_text().replace("\tH2\t", "\tH3\t"))
    assert main(f"{command} -o {prep}-invalid") == 1
