"""Placement routing, copy preservation and repeat-run safeguards."""

import hashlib
import json
import random
import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest
from twig.cli.subcommands import get_parser_align_cds
from twig.locus.annotation import _unique_fasta
from twig.seqlab import adaptive_enrichment as adaptive
from twig.seqlab.align_cds import run_align_cds
from twig.utils import TwigError


def test_weak_shift_requires_independent_peers():
    peers = [[n, "gene", 0, 150] for n in "AAB"]
    row = dict(peers=peers, reference_hits=[["ref", "gene", 1, 30]], taxon="Q")
    flags = {"Q": ["alternative_frame_hit"]}

    def get(mode="adaptive-evidence", s="ATGGCT"):
        return adaptive._plan({"Q": s}, flags, {"Q": row}, mode)["Q"]["route"]

    assert get() == "macse"
    peers.append(["Q", "self", 0, 300])
    assert get() == "macse"
    peers.append(["C", "gene", 0, 150])
    assert get() == "add"
    assert get("adaptive") == "macse"
    for seq in ("ATGTAGGCT", "ATGGC", "ATGTGN"):
        assert get(s=seq) == "macse"
    peers.append(["D", "alt", 2, 31])
    assert get() == "macse"
    flags["Q"] = ["user_designated_uncertain"]
    assert get() == "macse"


def test_profile_rejects_shifted_backbone(monkeypatch, tmp_path):
    monkeypatch.setattr(adaptive.shutil, "which", lambda name: name)
    monkeypatch.setattr(
        adaptive,
        "run_command",
        lambda *a, **kw: SimpleNamespace(
            returncode=0, stdout=">0\nMA-\n>1\nM-A\n>2\nMAA\n"
        ),
    )
    with pytest.raises(TwigError, match="columns"):
        adaptive._extend({"a": "MA", "b": "MA"}, {"c": "MAA"}, "add", tmp_path)


@pytest.mark.skipif(not shutil.which("mafft"), reason="needs MAFFT")
def test_mafft_projections_and_cache(tmp_path, monkeypatch):
    from twig.seqlab import align_cds

    monkeypatch.setattr(align_cds, "BIN_MACSE", __file__)
    rng = random.Random(300)
    seq = "".join(
        rng.choices(
            "ACT CGT GAT ATG GCT AGC CTG CTC TAT TGG ACC TTT GAG".split(), k=130
        )
    )
    d = {f"{t}__id description": seq + "TGA" for t in "ABC"}
    d["D__frag"] = seq[12:144]
    d["E__insert"] = seq[:210] + "GCTTGGGAC" + seq[210:]
    src = tmp_path / "pre.fa"
    src.write_text("".join(f">{n}\n{s}\n" for n, s in d.items()))
    ev = tmp_path / "evidence.json"
    ev.write_text(
        json.dumps(
            dict(
                method="homolog-blocks",
                sequences={
                    n: dict(
                        trimmed_cds_sha256=hashlib.sha256(s.encode()).hexdigest(),
                        flags=["low_independent_coverage"] if n[0] in "DE" else [],
                    )
                    for n, s in d.items()
                },
            )
        )
    )
    dest = tmp_path / "aligned.fa"
    args = get_parser_align_cds().parse_args(
        [
            "-i",
            str(src),
            "-o",
            str(dest),
            "--pre-evidence",
            str(ev),
            "--engine",
            "hybrid",
            "--enrichment-method",
            "adaptive",
        ]
    )
    run_align_cds(args)
    out = dict(_unique_fasta(dest))
    assert list(out) == list(d)
    assert {n: s.replace("-", "") for n, s in out.items()} == d
    report = json.loads(Path(str(dest) + ".engine.json").read_text())
    assert report["placements"]["D__frag"]["placed_by"] == "addfragments"
    assert report["placements"]["E__insert"]["placed_by"] == "add"
    assert {"backbone", "add", "addfragments", "project"} <= report["seconds"].keys()
    args.enrichment_method = "macse"
    with pytest.raises(TwigError, match="Existing alignment"):
        run_align_cds(args)
    args.enrichment_method = "adaptive"
    args.engine = "macse"
    with pytest.raises(TwigError, match="hybrid"):
        run_align_cds(args)


def test_profile_and_defaults():
    from twig.seqlab.align_settings import _resolve, _grid, _argv

    d = _resolve({}, preset="hybrid")
    assert "enrichment-method" not in d["align-cds"]
    grid = _grid(["align-cds.enrichment-method=macse,adaptive,adaptive-evidence"])
    assert grid["profile-01"] == d
    for n, name in ((2, "adaptive"), (3, "adaptive-evidence")):
        opts = grid[f"profile-0{n}"]["align-cds"]
        assert opts["enrichment-method"] == name
        assert "--enrichment-method" in _argv(opts)
    with pytest.raises(TwigError):
        _resolve({"align-cds": {"engine": "macse", "enrichment-method": "adaptive"}})
    with pytest.raises(TwigError):
        _grid(["align-cds.enrichment-method=auto"])


def test_malformed_or_own_frame_evidence_cannot_unlock_protein_route():
    peers = [[n, "locus", 0, 500] for n in "ABC"] + [["D", "weak", 1, 12]]
    row = {"taxon": "AH1", "biological_taxon": "A", "peers": peers}
    args = ({"Q": "ATGGCT"}, {"Q": ["alternative_frame_hit"]}, {"Q": row})
    assert adaptive._plan(*args, "adaptive-evidence")["Q"]["route"] == "macse"
    peers.append(["E", "locus", 0, 500])
    assert adaptive._plan(*args, "adaptive-evidence")["Q"]["route"] == "add"
    for bad in (
        None,
        [["old"]],
        [[None, "gene", 0, 42]],
        [["a", "b", 2, float("nan")]],
    ):
        row["reference_hits"] = bad
        for method in ("adaptive", "adaptive-evidence", "macse"):
            assert adaptive._plan(*args, method)["Q"]["route"] == "macse"
