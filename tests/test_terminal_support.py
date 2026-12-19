"""Test anchored terminal previews independently of production filtering."""

from types import SimpleNamespace

import pytest

from twig.locus.annotation import _TABLE
from twig.seqlab.homology_preview import _preview
from twig.seqlab.local_homology import _read
from twig.seqlab.terminal_support import _terminals
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file

_CORE = "YQPENGLHWVIAYDGSNPWLSVEM"
_LEFT = "AFWDNEIVSLAK"
_RIGHT = "ILSKGHARLYTS"
_NAMES = tuple(f"T{i}__copy" for i in range(8))
_CODONS = {aa: nt for nt, aa in _TABLE.items()} | {"-": "---", "X": "NNN"}
_LIMITS = SimpleNamespace(min_retained_nt_length=25, min_pair_overlap=10)


def _rows(peps):
    if isinstance(peps, str):
        peps = dict.fromkeys(_NAMES, peps)
    return {n: "".join(_CODONS[a] for a in row) for n, row in peps.items()}, peps


def _trial(tmp_path, name, peps):
    folder = tmp_path / name
    folder.mkdir(parents=True)
    trial = dict(coverage="eligible")
    for ext, rows in zip(("nt", "aa"), _rows(peps), strict=True):
        path = folder / f"filtered.{ext}.fa"
        path.write_text("".join(f">{n}\n{seq}\n" for n, seq in rows.items()))
        trial[f"{ext}_sha256"] = digest_file(path)
    return trial


def _run(root, trials, winner="configured"):
    return _preview(
        root,
        trials,
        winner,
        dict(homology_preview="terminals"),
        _LIMITS,
        root / "local",
    )


@pytest.mark.parametrize("winner", ["configured", "skip-trimal"])
def test_both_ends_keep_configured_core_and_original_files(tmp_path, winner):
    # The internal omitted column is deliberately identical across all copies.
    # Restoring the ends must not reinsert it.
    trials = {
        "configured": _trial(tmp_path, "configured", _CORE),
        "skip-trimal": _trial(
            tmp_path, "skip-trimal", _LEFT + _CORE[:12] + "C" + _CORE[12:] + _RIGHT
        ),
    }
    audit, trial = _run(tmp_path, trials, winner)
    if winner == "skip-trimal":
        assert audit["columns"] == [["skip-trimal", i + 1] for i in range(49)]
        assert trial is None and audit["status"] == "unchanged"
        return
    assert audit["status"] == "advisory" and audit["initial"] == winner
    assert audit["columns"][11:13] == [["skip-trimal", 12], ["configured", 1]]
    assert audit["columns"][-13:-11] == [["configured", 24], ["skip-trimal", 38]]
    assert trial["coverage"] == "eligible"
    for ext, rows in zip(("nt", "aa"), _rows(_LEFT + _CORE + _RIGHT), strict=True):
        assert _read(tmp_path / "local" / f"filtered.{ext}.fa") == rows
        for name, info in trials.items():
            assert (
                digest_file(tmp_path / name / f"filtered.{ext}.fa")
                == info[f"{ext}_sha256"]
            )


@pytest.mark.parametrize("tail", ["P" * 12, "PS" * 6, "-----K------", "ACDT", "X" * 12])
def test_no_borrowing_from_good_core(tmp_path, tail):
    trials = {
        "configured": _trial(tmp_path, "configured", _CORE),
        "skip-trimal": _trial(tmp_path, "skip-trimal", _CORE + tail),
    }
    audit, trial = _run(tmp_path, trials)
    assert trial is None and audit["terminals"]["right"]["restored"] == 0
    assert not (tmp_path / "local").exists()


def test_weak_flank_or_intervening_block_stops_extension():
    samples = {n: n for n in _NAMES}
    audit = {}
    assert _terminals(_rows("P" * 24), _rows("P" * 24 + _RIGHT), samples, audit) is None
    assert audit["terminals"]["right"]["reason"] == "weak_anchor"
    rows = _rows(_CORE + _RIGHT + "P" * 12 + _LEFT)
    assert _terminals(_rows(_CORE), rows, samples, {}) == _rows(_CORE + _RIGHT)


def test_minority_error_is_masked_and_true_gap_stays_gap():
    peps = dict.fromkeys(_NAMES, _CORE + _RIGHT)
    peps[_NAMES[-1]] = _CORE + "-" * 12
    peps[_NAMES[-2]] = _CORE + _LEFT
    peps[_NAMES[-3]] = _CORE + _RIGHT[:-1] + "*"
    audit = {}
    nt, aa = _terminals(_rows(_CORE), _rows(peps), {n: n for n in _NAMES}, audit)
    assert aa[_NAMES[-1]] == peps[_NAMES[-1]]
    assert nt[_NAMES[-1]].endswith("-" * 36)
    assert nt[_NAMES[-2]].endswith("N" * 36)
    assert aa[_NAMES[-2]] == _CORE + "X" * 12
    assert aa[_NAMES[-3]] == _CORE + _RIGHT[:-1] + "X"
    assert audit["terminal_masks"] == {
        _NAMES[-2]: list(range(25, 37)),
        _NAMES[-3]: [36],
    }


def test_many_paralogs_cannot_substitute_for_independent_samples():
    samples = {n: "A" if i < 5 else n for i, n in enumerate(_NAMES)}
    peps = {n: _CORE + (_RIGHT if t == "A" else "-" * 12) for n, t in samples.items()}
    assert _terminals(_rows(_CORE), _rows(peps), samples, {}) is None


def test_repeated_boundary_and_mismatched_or_changed_sources(tmp_path):
    trials = {
        "configured": _trial(tmp_path, "configured", _CORE),
        "skip-trimal": _trial(tmp_path, "skip-trimal", _CORE + _CORE),
    }
    audit, trial = _run(tmp_path, trials)
    assert trial is None and audit["reason"] == "ambiguous_projection"
    trials["skip-trimal"]["aa_sha256"] = "untrusted"
    with pytest.raises(TwigError, match="Changed skip-trimal"):
        _run(tmp_path, trials)
    trials["skip-trimal"]["coverage"] = "below_min_samples"
    assert _run(tmp_path, trials)[0]["reason"] == "ineligible_comparison"
    audit = {}
    assert _terminals(_rows(_CORE), _rows({"other": _CORE + _RIGHT}), {}, audit) is None
    assert audit["reason"] == "different_tips"


def test_skip_winner_already_contains_exact_preview(tmp_path):
    trials = {
        "configured": _trial(tmp_path, "configured", _CORE),
        "skip-trimal": _trial(tmp_path, "skip-trimal", _CORE + _RIGHT),
    }
    audit, trial = _run(tmp_path, trials, "skip-trimal")
    assert audit["terminals"]["right"]["restored"] == 12
    assert audit["status"] == "unchanged" and trial is None


def test_weak_run_cannot_hide_between_windows():
    tails = {
        n: _RIGHT[:-2] + "ACDEFGHI"[i] * 4 + _LEFT[2:] for i, n in enumerate(_NAMES)
    }
    rows = _rows({n: _CORE + tail for n, tail in tails.items()})
    audit = {}
    out = _terminals(_rows(_CORE), rows, {n: n for n in tails}, audit)
    assert audit["terminals"]["right"]["reason"] == "weak_run"
    assert audit["terminals"]["right"]["weak_run"] == [35, 38]
    assert out == _rows(_CORE + _RIGHT[:-2])


def test_skip_winner_only_masks_unsupported_extension_cells(tmp_path):
    backbone = _CORE[:12] + "C" + _CORE[12:]
    expanded = dict.fromkeys(_NAMES, backbone + _RIGHT)
    expanded[_NAMES[0]] = backbone + _LEFT
    trials = {
        "configured": _trial(tmp_path, "configured", _CORE),
        "skip-trimal": _trial(tmp_path, "skip-trimal", expanded),
    }
    audit, trial = _run(tmp_path, trials, "skip-trimal")
    assert trial and audit["terminal_masks"] == {_NAMES[0]: list(range(26, 38))}
    expanded[_NAMES[0]] = backbone + "X" * 12
    assert _read(tmp_path / "local/filtered.aa.fa") == expanded


def test_standalone_preserves_configured_when_skip_scores_higher(tmp_path, monkeypatch):
    from twig.cli.subcommands import get_parser_align_post
    from twig.seqlab import adaptive_post

    def stage(operation, parser, options, expected, prefix):
        label = prefix.parent.name
        raw = _CORE + _RIGHT if label == "skip-trimal" else _CORE
        info = _trial(prefix.parent.parent, label, raw)
        info.update(
            status="completed",
            error=None,
            manifest="unused",
            stages={
                "final_export": {
                    "shared_codons": len(raw),
                    "assembly_codon_occupancy": 1.0,
                }
            },
        )
        return info

    monkeypatch.setattr(adaptive_post, "_run_stage", stage)
    monkeypatch.setattr(adaptive_post, "_describe", lambda receipt, *args: receipt)
    source = tmp_path / "raw.fa"
    source.write_text(
        "".join(f">{n}\n{row}\n" for n, row in _rows(_CORE + _RIGHT)[0].items())
    )
    prefix = tmp_path / "filtered"
    result = adaptive_post._adaptive_post(
        None,
        get_parser_align_post,
        ["-i", source, "-o", prefix],
        prefix,
        source,
        dict(homology_preview="terminals", keep_configured=True),
    )
    assert result["selected"] == "configured"
    for ext, rows, extended in zip(
        ("nt", "aa"), _rows(_CORE), _rows(_CORE + _RIGHT), strict=True
    ):
        file = f"filtered.{ext}.fa"
        assert _read(tmp_path / file) == rows
        assert _read(tmp_path / "filtered.candidates" / "local" / file) == extended


def _paralogs(tmp_path, core, expanded, winner="configured", **policy):
    trials = {
        "configured": _trial(tmp_path, "configured", core),
        "skip-trimal": _trial(tmp_path, "skip-trimal", expanded),
    }
    return _preview(
        tmp_path,
        trials,
        winner,
        dict(homology_preview="paralog-terminals", **policy),
        _LIMITS,
        tmp_path / "local",
    )


def test_large_paralog_extension_preserves_core_and_row_set(tmp_path):
    # An unrelated expansion is too ambiguous to support an extension.
    # Its private insertions must not prevent the smaller lineage voting.
    core = {f"T{i}__copy{j}": _CORE[::-1] for i in range(8) for j in range(16)}
    core.update(dict.fromkeys(_NAMES, _CORE))
    extra = {
        n: s + ("-" + _RIGHT if s == _CORE else "W" + "P" * 12) for n, s in core.items()
    }
    del extra[_NAMES[0]]
    extra["T0__unseen"] = _CORE + "K" + _LEFT
    audit, trial = _paralogs(tmp_path, core, extra)
    assert trial and audit["roster"]["excluded_samples"] == ["T0"]
    assert audit["terminals"]["right"]["restored"] == 12
    assert audit["columns"][-12] == ["skip-trimal", 26]
    assert audit["terminals"]["right"]["cohorts"][0]["supported_columns"] == list(
        range(26, 38)
    )
    rows = _read(tmp_path / "local/filtered.aa.fa")
    assert list(rows) == list(core)
    assert all(rows[n].startswith(s) for n, s in core.items())
    assert rows[_NAMES[0]] == _CORE + "X" * 12
    assert rows[_NAMES[1]] == _CORE + _RIGHT
    assert rows["T0__copy0"] == _CORE[::-1] + "X" * 12
    assert _read(tmp_path / "local/filtered.nt.fa") == _rows(rows)[0]
    assert _read(tmp_path / "configured/filtered.aa.fa") == core


@pytest.mark.parametrize(
    "rival,reason",
    [
        (_CORE, "no_reciprocal_cohort"),
        (_CORE[:-1] + "C", "no_reciprocal_cohort"),
        (_CORE[::-1], "competing_cohorts"),
    ],
)
def test_paralog_ties_or_competing_groups_never_merge(tmp_path, rival, reason):
    core = {**dict.fromkeys(_NAMES, _CORE), **{n + "B": rival for n in _NAMES}}
    audit, trial = _paralogs(tmp_path, core, {n: s + _RIGHT for n, s in core.items()})
    assert trial is None and audit["terminals"]["right"]["reason"] == reason


@pytest.mark.parametrize("duplicate", [0, 12, 23])
def test_terminal_ambiguity_is_boundary_specific(tmp_path, duplicate):
    repeated = _CORE[:duplicate] + _CORE[duplicate] + _CORE[duplicate:]
    audit, trial = _paralogs(tmp_path, _CORE, _LEFT + repeated + _RIGHT)
    ends = audit["terminals"]
    assert trial and ends["left"]["restored"] == (0 if duplicate == 0 else 12)
    assert ends["right"]["restored"] == (0 if duplicate == 23 else 12)
    assert audit["unique_core_columns"] == len(_CORE) - 1


def test_unchanged_adaptive_winner_and_different_tips(tmp_path):
    extra = dict.fromkeys(_NAMES, _CORE + _RIGHT)
    extra["T0__rival"] = _CORE + _LEFT
    audit, trial = _paralogs(tmp_path, _CORE, extra, "skip-trimal")
    assert trial is None and audit["reason"] == "already_present"
    assert audit["terminals"]["right"]["already_present"] == 12
    assert audit["terminals"]["right"]["restored"] == 0
    assert _read(tmp_path / "skip-trimal/filtered.aa.fa") == extra


def test_haplotypes_cannot_supply_independent_samples(tmp_path):
    assembly_map = {f"T{i}": f"sample{i//2}" for i in range(8)}
    extra = dict.fromkeys(_NAMES, _CORE + _LEFT)
    extra["T0__another"] = _CORE + _LEFT
    audit, trial = _paralogs(tmp_path, _CORE, extra, assembly_map=assembly_map)
    assert trial is None and audit["reason"] == "insufficient_complete_samples"
    assert audit["roster"]["voting_samples"] == 3


def test_large_guard_checks_comparison_before_projection(tmp_path):
    extra = {f"S{i}__copy": _CORE + _LEFT for i in range(1025)}
    audit, trial = _paralogs(tmp_path, _CORE, extra)
    assert trial is None and audit["reason"] == "terminal_resource_limit"


def test_terminal_cohort_may_not_bridge_masked_residues(tmp_path):
    audit, trial = _paralogs(tmp_path, _CORE, _CORE + "X" * 4 + _RIGHT)
    assert trial is None
    assert audit["terminals"]["right"]["cohorts"][0]["reason"] == "weak_run"
