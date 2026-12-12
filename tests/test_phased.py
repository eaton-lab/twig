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
