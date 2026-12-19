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
    assert trial["species_context"]["unmapped_samples"] == ["E"]
    assert len((out / "members.tsv").read_text().splitlines()) == 5


def test_deferred_manifest_and_stale_inputs(tmp_path):
    import json

    from twig.cli.main import main
    from twig.utils.provenance_schema import digest_file

    root = tmp_path / "align"
    pre = root / "twig-pre/OG1/pre.nt.fa"
    pre.parent.mkdir(parents=True)
    pre.write_text(
        "".join(
            f">{t}__copy\nGCTGCTGCTTTGTCGTTGTCG{c}\n"
            for t, c in zip("ABCD", ["GCT", "TTT", "AAT", "GAT"])
        )
    )
    tree = tmp_path / "sp.nwk"
    tree.write_text("((A,B),(C,D));")
    (root / "run.json").write_text(
        json.dumps(dict(signature=dict(groups=["OG1", "OG2", "OG3"])))
    )
    for g, state in (("OG1", "deferred"), ("OG2", "completed")):
        receipt = root / "twig-post" / g / "family.json"
        receipt.parent.mkdir(parents=True)
        receipt.write_text(
            json.dumps(
                dict(
                    family=[g, state],
                    files={str(pre.relative_to(root)): digest_file(pre)},
                )
            )
        )
    out = tmp_path / "result"
    command = f"align-resolve -i {root} --deferred --species-tree {tree} --target 2"
    assert main(f"{command} -o {out}") == 0
    summary = json.loads((out / "previews.json").read_bytes())
    assert [r["group"] for r in summary["families"]] == ["OG1"]
    assert summary["species_tree_sha256"] == digest_file(tree)
    assert summary["families"][0]["preview_sha256"] == digest_file(
        out / "OG1/preview.json"
    )
    assert main(f"{command} -o {out}") == 1
    assert (
        main(
            f"align-resolve -i {pre} -o {tmp_path}/single --species-tree {tree} --target 2"
        )
        == 0
    )
    assert (tmp_path / "single/members.tsv").read_bytes() == (
        out / "OG1/members.tsv"
    ).read_bytes()
    pre.write_text(pre.read_text().replace("GCT", "GAT"))
    assert main(f"{command} -o {tmp_path}/changed") == 1
    assert not (tmp_path / "changed").exists()


def test_impact_ignores_block_permutations_and_counts_withheld(tmp_path):
    from twig.seqlab.align_resolve import _comparison

    rows = dict(a=("B1",), b=("B1",), c=("B2",), d=("B2",))
    new = dict(a=("B2",), b=("B2",), c=("B1",), d=("B1",))
    assert not any(_comparison(tmp_path / "swap.tsv", "abcd", rows, new).values())
    new.update(b=("B1",), d=("",), e=("B1",))
    assert _comparison(tmp_path / "diff.tsv", "abcde", rows, new) == dict(
        newly_placed=1, newly_withheld=1, lost_pairs=2, gained_pairs=3
    )
