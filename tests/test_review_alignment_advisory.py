"""Read-only alignment advisories must preserve the eligible tree input."""

import json
from pathlib import Path

from test_live_review import G1, _args
from twig.review.alignment_advisory import _alignment_advisory
from twig.review.live import _LiveReview
from twig.review.packet import _cases
from twig.review.session import _history
from twig.utils.provenance_schema import _atomic_json, digest_file


def _screen(nt):
    seqs = {f"T{i}__p": seq for i, seq in enumerate(nt)}
    copies = {pid: {"assembly": pid.split("__")[0]} for pid in seqs}
    return _alignment_advisory(seqs, copies)


def test_window_coordinates_and_separation():
    flanks = "GCC" * 45
    nt = ["GCC" * 120] * 6 + [flanks + codon * 30 + flanks for codon in ("CTT", "TTT")]
    screen = _screen(nt)
    w = next(w for w in screen["windows"] if w["start"] == 46)
    assert (w["end"], w["copies"], w["coherent"], w["evaluated"]) == (
        75,
        ["T6__p", "T7__p"],
        6,
        8,
    )
    assert not screen["splits"] and not screen["extreme"]
    split = _screen(["GCC" * 120] * 4 + ["TTT" * 120] * 4)
    assert [g["copies"] for g in split["groups"]] == [
        [f"T{i}__p" for i in range(4)],
        [f"T{i}__p" for i in range(4, 8)],
    ]
    assert split["splits"] == [dict(first=1, second=2, identity=0)]
    assert split["extreme"] and not split["windows"]


def test_missing_comparisons_are_unassessed():
    for seqs in (
        [],
        ["GCC" * 29] * 8,
        ["!-N" * 110] * 8,
        ["TGA" * 110] * 8,
        ["GCC" * 50],
    ):
        assert _screen(seqs)["status"] == "unassessed"
    result = _screen(["GCC" * 50] * 8)
    assert result["evaluable_windows"] == 0 and not result["windows"]
    json.dumps(result, allow_nan=False)


def test_warned_family_exports_identical_tree_alignment(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    folder = root / "twig-post" / G1
    folder.mkdir(parents=True)
    src = folder / "filtered.nt.fa"
    nt = ["GCC" * 120] * 6 + ["GCC" * 45 + x * 30 + "GCC" * 45 for x in ("CTT", "TTT")]
    ids = [f"T{i}__p" for i in range(8)]
    src.write_text("".join(f">{p}\n{s}\n" for p, s in zip(ids, nt)))
    path = str(src.relative_to(root))
    sha = digest_file(src)
    _atomic_json(
        folder / "family.json",
        dict(
            inputs={},
            family=[G1, "completed", "eligible", 8, 8, path, sha],
            files={path: sha},
            copies=[[G1, p, p.split("__")[0], "retained", "retained"] for p in ids],
        ),
    )
    live = _LiveReview(args)
    queue = live._queue([])
    data, version, _ = live._context(G1, [])
    item = data["families"][G1]
    case = next(_cases(G1, item, {}, digest_file(folder / "family.json"), version))
    assert case["evidence"]["alignment_advisory"]["windows"]
    assert case["evidence"]["gate"]["value"] == "baseline"
    batch = Path(live._publish(queue, [], "test")["path"])
    assert (
        batch / "gene-trees" / "alignments" / f"{G1}.nt.fa"
    ).read_bytes() == src.read_bytes()
    assert not _history(live.db)
