import numpy as np
import pytest
from twig.seqlab.align_resolve import _preview
from twig.seqlab.species_blocks import _choose_cut, _species_context
from twig.utils import TwigError


def test_unrooted_advisory_tiebreak(tmp_path):
    tree = tmp_path / "species.nwk"
    group = frozenset(range(8))
    plain = frozenset([0, 1, 2, 3])
    repeated = frozenset([0, 2, 4, 6])
    candidates = {plain, repeated}
    assert _choose_cut(group, candidates, np.ones(8), None, None) == plain
    # Equal-sized cuts can separate clades or preserve both clades in both blocks.
    for newick in ("((A,B),(C,D));", "(D,(C,(B,A)));", "(A,B,C,D);"):
        tree.write_text(newick)
        ctx = _species_context(tree, dict(enumerate("AABBCCDD")))
        masks = [ctx["bits"][t] for t in "AABBCCDD"]
        chosen = _choose_cut(group, candidates, np.ones(8), ctx, masks)
        assert chosen == (plain if newick == "(A,B,C,D);" else repeated)
        assert _choose_cut(group, candidates, np.array([5, 1] * 4), ctx, masks) == plain


def test_species_tree_identity_and_preservation(tmp_path):
    pre = tmp_path / "pre.nt.fa"
    pre.write_text(
        "".join(
            f">{t}__p\nGCTGCTGCTTTGTCGTTGTCG{c}\n"
            for t, c in zip("ABCE", ["GCT", "TTT", "AAT", "GAT"])
        )
    )
    tree = tmp_path / "species.nwk"
    out = tmp_path / "trial"
    for newick in ("((A,A),(B,C));", "((V,W),(X,Y));"):
        tree.write_text(newick)
        with pytest.raises(TwigError):
            _preview(pre, out, target=2, landmarks=4, align=False, species_tree=tree)
        assert not out.exists()
    tree.write_text("((A,B),(C,D));")
    trial = _preview(pre, out, target=2, landmarks=4, align=False, species_tree=tree)
    assert trial["species_context"]["unmapped_taxa"] == ["E"]
    assert len((out / "members.tsv").read_text().splitlines()) == 5
