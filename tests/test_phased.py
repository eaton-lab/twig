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


@pytest.mark.parametrize("mode", ["fixture", "pair-fit", "geometric-rbh"])
def test_phased_cli_roundtrip(tmp_path, mode):
    import csv
    import json
    import shutil

    from twig.cli.main import main

    if not shutil.which("diamond"):
        pytest.skip("requires DIAMOND")
    if mode != "fixture" and not shutil.which("mcl"):
        pytest.skip("requires MCL")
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
    # Retain a deterministic handoff check on runners without MCL. With MCL
    # installed, both scoring modes also exercise the actual graph partition.
    if mode == "fixture":
        mcl = tmp_path / "fixture-mcl"
        mcl.write_text(
            "#!/usr/bin/env python3\nimport sys,pathlib\nif '--version' in sys.argv: print('fixture')\nelse: pathlib.Path(sys.argv[sys.argv.index('-o')+1]).write_text('begin\\n0 0 1 2 $\\n)\\n')\n"
        )
        mcl.chmod(0o700)
        options = f"--scoring geometric-rbh --mcl {mcl}"
    else:
        options = f"--scoring {mode}"
    assert main(f"families -s {hits} {options} -o {fam}") == 0
    command = (
        f"prepare --samples {manifest} --groups {fam}/memberships.tsv --min-samples 2"
    )
    assert main(f"{command} -o {prep}") == 0
    with (prep / "orthogroups/manifest.tsv").open() as stream:
        (row,) = csv.DictReader(stream, delimiter="\t")
    assert int(row["taxa"]) == 2 and int(row["members"]) == 3
    from twig.seqlab.align_post import _load_coverage, _retained_taxa
    from twig.seqlab.alignment_exclusions import _coverage

    rule = tmp_path / "coverage.tsv"
    rule.write_text("group\tmin_samples\tsamples\nrequired\t1\tA\nother\t1\t@others\n")
    assert (
        main(
            f"prepare -i {manifest} -g {fam}/memberships.tsv --min-samples-map {rule} -o {prep}-map"
        )
        == 0
    )
    policy = json.loads(
        (tmp_path / "prep-map/orthogroups/selection/receipt.json").read_text()
    )
    assert _coverage(policy, {"AH1", "AH2"})["failed"] == ["other"]
    assert not _coverage(policy, {"AH1", "AH2", "B"})["failed"]
    roster, _, _ = _load_coverage(rule, manifest)
    assert _retained_taxa(["AH1__id1", "AH2__id1"], roster) == {"A"}
    assert (
        json.loads((prep / "prepare.json").read_text())["assemblies"]
        == search["assemblies"]
    )
    manifest.write_text(manifest.read_text().replace("\tH2\t", "\tH3\t"))
    assert main(f"{command} -o {prep}-invalid") == 1
    assert (
        main(f"diamond-pw -i {manifest} -o {hits}-changed --extend-from {hits} --plan")
        == 1
    )


def test_check_phased_evidence_before_review(monkeypatch):
    from twig.review.native import _bound_neighborhoods
    from twig.review.phased import _phase_evidence

    identities = {
        s: dict(individual="v", biological_taxon="A", haplotype=s) for s in ("a", "b")
    }
    parents = {
        s + "__" + g: dict(contig="chr", gene=g, kind="gff")
        for s, g in [("a", "g1"), ("b", "g1"), ("b", "g2")]
    }
    partners = list(_phase_candidates(identities, parents))
    assert len(partners) == 2
    bundle = {"samples": {"a": {}, "b": {}}}
    _phase_evidence(bundle, {"OG1": partners})
    assert all(p["status"] == "insufficient_evidence" for p in partners)
    monkeypatch.setattr(
        "twig.review.phased._compare_phase",
        lambda a, b: dict(status="paired_neighborhood"),
    )
    _phase_evidence(bundle, {"OG1": partners})
    assert all(p["status"] == "ambiguous_partners" for p in partners)
    item = dict(
        source_parents=parents,
        seqs=dict.fromkeys(parents, "AAA"),
        copies={p: dict(taxon=p[0]) for p in parents},
    )
    report = dict(receipt="pin", pairs=[], phased=partners)
    _bound_neighborhoods(report, "pin", item)
    parents["b__g1"]["gene"] = "moved"
    with pytest.raises(TwigError, match="native parent"):
        _bound_neighborhoods(report, "pin", item)
