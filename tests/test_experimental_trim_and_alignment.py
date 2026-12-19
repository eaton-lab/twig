"""Tests for opt-in fragment decisions, cached searches and codon projection."""

import csv
import hashlib
import json
import shutil
import sqlite3
from pathlib import Path

import pytest

from twig.cli.subcommands import get_parser_align_cds, get_parser_align_pre
from twig.locus.annotation import _unique_fasta
from twig.seqlab import align_cds, homolog_blocks
from twig.seqlab.interval_alignment import _reviewed_mask
from twig.seqlab.protein_alignment import _align_experimental, _project, _screen
from twig.seqlab.trace_cache import _cached_search
from twig.seqlab.trim_aliases import _alias_input, _expand_aliases
from twig.utils import TwigError


def test_project_preserves_synonymous_codons_original_stops_and_gaps():
    projected = _project({"A": "ATGGCGTAG", "B": "ATGTTTGCT"}, {"A": "M-A", "B": "MFA"})
    assert projected == {"A": "ATG---GCGTAG", "B": "ATGTTTGCT---"}
    with pytest.raises(TwigError, match="Translation"):
        _project({"A": "ATG"}, {"A": "Q"})


def test_review_only_applies_supported_internal_codons():
    def d(kind, interval, decision):
        return dict(
            kind=kind,
            interval=interval,
            decision=decision,
            proposed_mask=interval,
            applied=False,
            reason="alternative_reading_frame",
        )

    review = [
        d("internal", [20, 36], "trim_candidate"),
        d("internal", [45, 66], "uncertain"),
        d("right", [75, 90], "trim_candidate"),
    ]
    report = dict(masked=[(18, 36), (45, 66)], fragment_review=review, flags=[])
    _reviewed_mask(report, "A" * 30, {}, "A", {})
    assert report["masked"] == [(21, 36)]
    assert [x["applied"] for x in review] == [True, False, False]
    assert "protected_disputed_fragment" in report["flags"]


def test_anchored_local_alignment_records_coordinates_and_never_excises():
    decision = dict(
        kind="internal",
        interval=[36, 72],
        decision="uncertain",
        reason="partial_or_competing_match",
        proposed_mask=None,
        applied=False,
    )
    protein = "MSPKWRTCYHILGADFMNQPVTSRFEWILMAAEKSPQ"
    hsp = [(0, 12, 0, 12), (24, len(protein), 24, len(protein))]
    peers = {"B": {(0, "sub"): [(100, hsp)]}}
    report = dict(masked=[(36, 72)], fragment_review=[decision], flags=[])
    _reviewed_mask(report, protein, peers, "A", {("B", "sub"): protein})
    assert not report["masked"] and decision["decision"] == "keep"
    assert decision["local_comparisons"][0]["interval_identical"] == 12
    assert decision["local_comparisons"][0]["subject_aa"] == [4, 32]


def test_cache_keys_hits_absences_and_invalidation(tmp_path):
    calls = []

    def search(q, o):
        seqs = dict(_unique_fasta(q))
        calls.append(list(seqs.values()))
        o.write_text("".join(n + "\tmatch\n" for n, s in seqs.items() if s == "ABC"))

    q, out = tmp_path / "query", tmp_path / "hits.tsv"
    q.write_text(">a\nABC\n>b\nABC\n>c\nDEF\n")
    cache = tmp_path / "cache"
    _cached_search(q, out, cache, ["db", "1"], search)
    assert calls == [["ABC", "DEF"]] and out.read_text() == "a\tmatch\nb\tmatch\n"
    q.write_text(">new\nDEF\n>changed_name\nABC\n")
    _cached_search(q, out, cache, ["db", "1"], search)
    assert len(calls) == 1 and out.read_text() == "changed_name\tmatch\n"
    _cached_search(q, out, cache, ["db2", "1"], search)
    assert len(calls) == 2
    with sqlite3.connect(cache / "raw-hsps.sqlite") as db:
        db.execute("update hits set checksum='wrong'")
    with pytest.raises(sqlite3.DatabaseError, match="Corrupt"):
        _cached_search(q, out, cache, ["db2", "1"], search)


def test_diamond_cache_failure_preserves_uncached_hits(tmp_path, monkeypatch):
    query = tmp_path / "query.fa"
    query.write_text(">a\nABC\n>b\nABC\n>c\nDEF\n")
    diamond = tmp_path / "diamond"
    diamond.touch()
    monkeypatch.setattr(homolog_blocks, "_DIAMOND", diamond)
    monkeypatch.setattr(homolog_blocks, "record_event", lambda *a, **k: None)
    monkeypatch.setattr(homolog_blocks, "capture_artifact", lambda *a, **k: None)
    calls = []

    def command(*args):
        if args == ("version",):
            return "fixture"
        assert args[args.index("--algo") + 1] == "1"
        assert "--tmpdir" in args
        calls.append(args)
        source = args[args.index("--query") + 1]
        dest = args[args.index("--out") + 1]
        dest.write_text(
            "".join(
                f"{name}\tmatch\n"
                for name, seq in _unique_fasta(source)
                if seq == "ABC"
            )
        )

    monkeypatch.setattr(homolog_blocks, "_command", command)
    cache = tmp_path / "cache"
    output = tmp_path / "hits.tsv"
    for location in (None, cache, cache):
        homolog_blocks._search(
            query, diamond, output, True, location, "db", fixed_seeds=True
        )
        assert output.read_text() == "a\tmatch\nb\tmatch\n"
    assert len(calls) == 2
    (cache / "raw-hsps.sqlite").write_text("invalid SQLite file")
    homolog_blocks._search(query, diamond, output, True, cache, "db", fixed_seeds=True)
    assert len(calls) == 3
    assert output.read_text() == "a\tmatch\nb\tmatch\n"


def test_macse_aliases_scope_expand_and_fail_atomically(tmp_path):
    source = tmp_path / "original.fa"
    source.write_text(
        ">a kinase\nATG\n>b kinase\nATG\n>c\nATG\n>d\nATG\n>orphan\nATG\n>orphan2\nATG\n"
    )
    parents = tmp_path / "parents.tsv"
    parents.write_text(
        "protein_id\tassembly\tcontig\tgene_id\tparent_type\n"
        + "".join(
            f"{n}\t{t}\t\t{g}\tassembler\n"
            for n, t, g in [
                ("a", "A", "g1"),
                ("b", "A", "g1"),
                ("c", "B", "g1"),
                ("d", "A", "g2"),
            ]
        )
    )
    src, aliases = _alias_input(source, parents, tmp_path)
    named = dict(_unique_fasta(src))
    assert len(named) == 5 and aliases["b kinase"] == "a kinase"
    pref = tmp_path / "test"
    outputs = [
        Path(str(pref) + s)
        for s in (".tmp.trimmed.nt.fa", ".tmp.trimmed.aa.fa", ".tmp.trimmed.mask")
    ]
    for path in outputs:
        path.write_text(src.read_text())
    info = Path(str(pref) + ".trim_info")
    info.write_text("seqName;x\na kinase;99\n")
    with pytest.raises(TwigError, match="disagree"):
        _expand_aliases(pref, aliases, tmp_path)
    assert all(p.read_bytes() == src.read_bytes() for p in outputs)
    info.write_text("seqName;x\n" + "".join(f"{n};99\n" for n in named))
    _expand_aliases(pref, aliases, tmp_path)
    assert [n for n, _ in _unique_fasta(outputs[0])] == list(aliases)
    with info.open() as f:
        assert len(list(csv.DictReader(f, delimiter=";"))) == 6


def test_changed_pre_evidence_and_compensating_frame(tmp_path):
    seq = "ATG" + "GCT" * 30
    p = tmp_path / "evidence.json"
    p.write_text(
        json.dumps(
            {
                "method": "homolog-blocks",
                "sequences": {
                    "A": {
                        "flags": ["alternative_frame_hit"],
                        "trimmed_cds_sha256": hashlib.sha256(seq.encode()).hexdigest(),
                    }
                },
            }
        )
    )
    assert _screen({"A": seq}, p, [])["A"] == ["alternative_frame_hit"]
    with pytest.raises(TwigError, match="Unverified"):
        _screen({"A": seq.replace("GCT", "GCC")}, p, [])
    assert _screen({"A": "ATGTAAGCT", "B": "ATGC"}, None, []) == {
        "A": ["ambiguous_partial_or_internal_stop"],
        "B": ["ambiguous_partial_or_internal_stop"],
    }


def test_defaults_and_controlled_no_loss_fallback(tmp_path, monkeypatch):
    src = tmp_path / "seq.fa"
    src.write_text(">A__x desc\nATGGCGTAG\n>B__y\nATGTTTTAG\n")
    args = get_parser_align_cds().parse_args(
        ["-i", str(src), "-o", str(tmp_path / "out")]
    )
    assert not args.pre_evidence
    # Check the resolved backend, including a command with explicit pretrim
    # evidence and an explicit override independent of flag order.
    with monkeypatch.context() as patch:

        class EngineSeen(Exception):
            pass

        def capture(options, **kwargs):
            raise EngineSeen(options["engine"])

        patch.setattr(align_cds, "_validate_cds", capture)
        for flags, engine in (
            ([], "macse"),
            (["--pre-evidence", "proof.json"], "hybrid"),
            (["--engine", "macse", "--pre-evidence", "proof.json"], "macse"),
        ):
            direct = get_parser_align_cds().parse_args(
                ["-i", str(src), "-o", str(tmp_path / "direct"), *flags]
            )
            with pytest.raises(EngineSeen, match=engine):
                align_cds.run_align_cds(direct)
    defs = get_parser_align_pre().parse_args(
        ["-i", str(src), "-o", str(tmp_path / "pre")]
    )
    assert defs.fragment_policy is None and not defs.reuse_identical_cds
    args.engine = "hybrid"
    monkeypatch.setattr(
        align_cds,
        "call_macse_align",
        lambda source, out, *_: shutil.copyfile(source, out),
    )
    _align_experimental(args)
    assert args.outpath.read_bytes() == src.read_bytes()
    receipt = json.loads(Path(str(args.outpath) + ".engine.json").read_text())
    assert receipt["fallback"] == "too_few_independent_backbone_copies"
    args.engine = "mafft-protein"
    args.seq_lr = ["A__"]
    with pytest.raises(TwigError, match="uncertain"):
        _align_experimental(args)


def test_hybrid_keeps_original_names_provenance_and_verifies_reuse(
    tmp_path, monkeypatch
):
    from twig.seqlab import protein_alignment

    records = {f"{t}__id description": "ATG" + "GCT" * 31 for t in "ABCD"}
    records["D__id description"] += "C"
    source = tmp_path / "input.fa"
    source.write_text("".join(f">{n}\n{s}\n" for n, s in records.items()))
    args = get_parser_align_cds().parse_args(
        ["-i", str(source), "-o", str(tmp_path / "out.fa"), "--engine", "hybrid"]
    )
    monkeypatch.setattr(align_cds, "BIN_MACSE", __file__)
    monkeypatch.setattr(
        protein_alignment, "_protein_msa", lambda proteins, work: proteins
    )

    def enrich(placement, backbone, allow_insertions, project, *, stage_snapshot):
        assert allow_insertions and not stage_snapshot
        clean = dict(_unique_fasta(backbone))
        uncertain = dict(_unique_fasta(placement.input))
        assert set(clean) == {"copy0", "copy1", "copy2"} and set(uncertain) == {"copy3"}
        placement.outpath.write_text(
            "".join(f">{n}\n{s}---\n" for n, s in clean.items())
            + f">copy3\n{uncertain['copy3']}!!\n"
        )
        placement.outpath.with_suffix(".fa.additions.tsv").write_text("tested\n")

    monkeypatch.setattr(align_cds, "_align_to_backbone", enrich)
    align_cds.run_align_cds(args)
    assert dict(_unique_fasta(args.outpath)).keys() == records.keys()
    event_file = next(tmp_path.glob("out.fa.provenance/*/events.jsonl"))
    assert not any(
        json.loads(s)["action"] == "exclude"
        for s in event_file.read_text().splitlines()
    )
    assert align_cds.run_align_cds(args) == 0
    args.backbone_min_sites += 1
    with pytest.raises(TwigError, match="Existing alignment"):
        align_cds.run_align_cds(args)
    args.backbone_min_sites -= 1
    args.engine = "macse"
    with pytest.raises(TwigError, match="different engine"):
        align_cds.run_align_cds(args)
    args.engine = "hybrid"
    args.force = True
    args.pre_evidence = args.outpath
    previous = args.outpath.read_bytes()
    with pytest.raises(TwigError, match="separate from the CDS and pretrim evidence"):
        align_cds.run_align_cds(args)
    assert args.outpath.read_bytes() == previous


@pytest.mark.parametrize(
    ("external", "reviewed", "expected"),
    [(False, False, None), (True, False, None), (False, True, "0"), (True, True, "1")],
)
def test_pinned_search_algorithm_only_for_opt_in(
    tmp_path, monkeypatch, external, reviewed, expected
):
    from twig.seqlab import homolog_blocks as hb

    commands = []
    monkeypatch.setattr(hb, "_command", lambda *args: commands.append(args))
    hb._search(
        tmp_path / "q",
        tmp_path / "db",
        tmp_path / "out",
        external,
        fixed_seeds=reviewed,
    )
    command = commands[0]
    assert (
        command[command.index("--algo") + 1] if "--algo" in command else None
    ) == expected


def test_hybrid_retries_only_changed_backbone_from_original_input(
    tmp_path, monkeypatch
):
    from twig.seqlab import protein_alignment

    source = tmp_path / "source.fa"
    seq = "ATG" + "GCT" * 30
    records = {name + "__p": seq for name in "ABC"}
    records["D__p"] = "TAG" + seq
    source.write_text("".join(f">{name}\n{dna}\n" for name, dna in records.items()))
    output = tmp_path / "out.fa"
    args = get_parser_align_cds().parse_args(
        ["-i", str(source), "-o", str(output), "--engine", "hybrid"]
    )
    monkeypatch.setattr(
        protein_alignment, "_protein_msa", lambda proteins, work: proteins
    )
    calls = []

    args.fallback_max_refine_iter = 7

    def joint(original, dest, max_iter, verbose):
        assert max_iter == 7
        calls.append(original)
        assert original == source
        dest.write_text(
            "".join(
                f">{n}\n{'---' if n != 'D__p' else ''}{dna}\n"
                for n, dna in records.items()
            )
        )

    def changed(*args, **kwargs):
        # The aligner moved a nonempty backbone column. This interior change
        # cannot be reconciled by inserting extra all-gap profile columns.
        align_cds._verify_profile({"A": "ATGGCT"}, {}, {"A": "GCTATG"}, {}, True)

    monkeypatch.setattr(align_cds, "call_macse_align", joint)
    monkeypatch.setattr(align_cds, "_align_to_backbone", changed)
    _align_experimental(args)
    receipt = json.loads(Path(str(output) + ".engine.json").read_text())
    assert calls == [source]
    assert receipt["fallback_refinement"] == 7
    assert receipt["backbone_site_check"] and receipt["backbone_assembly_check"]
    assert (receipt["used"], receipt["fallback"]) == (
        "macse",
        "enrichment_changed_backbone",
    )

    def backend(*args, **kwargs):
        raise align_cds._EnrichmentFailed("failed")

    monkeypatch.setattr(align_cds, "_align_to_backbone", backend)
    with pytest.raises(align_cds._EnrichmentFailed):
        _align_experimental(args)
    args.fallback_on_enrichment_error = True
    _align_experimental(args)
    assert calls.pop() == source
    assert (
        json.loads(Path(str(output) + ".engine.json").read_text())["fallback"]
        == "enrichment_backend_failed"
    )

    def broken_input(*args, **kwargs):
        raise TwigError("unexpected mismatched copy IDs")

    monkeypatch.setattr(align_cds, "_align_to_backbone", broken_input)
    with pytest.raises(TwigError, match="mismatched copy IDs"):
        _align_experimental(args)
    assert calls == [source]


def test_hybrid_backbone_counts_samples_per_position_and_positions_per_row():
    from twig.seqlab.protein_alignment import _shared_backbone

    msa = {"a": "M-FF", "a2": "M-FF", "b": "M-FF", "c": "-QFF"}
    samples = {"a": "A", "a2": "A", "b": "B", "c": "C"}
    assert _shared_backbone(msa, samples, 3, 2)
    assert not _shared_backbone(msa, samples, 3, 3)
    assert not _shared_backbone(msa, samples, 4, 1)


def test_edge_index_fallback_only_on_explicit_java_index_failure(tmp_path, monkeypatch):
    from argparse import Namespace
    from twig.seqlab import align_post

    rows = {"a": "---ATG!!!CCC---", "b": "---ATGNNNCCC---"}
    path = tmp_path / "input.fa"
    align_post.write_fasta_from_dict(path, rows)

    def fail(*args):
        raise TwigError("java.lang.StringIndexOutOfBoundsException")

    monkeypatch.setattr(align_post, "call_macse_trim_alignment", fail)
    args = Namespace(edge_min_coverage=0.5, edge_window_size=0)
    with pytest.raises(TwigError):
        align_post._trim_edges(path, rows, args)
    args.edge_index_fallback = True
    out = align_post._trim_edges(path, rows, args)
    assert align_post.parse_fasta_to_dict(out) == {"a": "ATG!!!CCC", "b": "ATGNNNCCC"}
    assert align_post.parse_fasta_to_dict(path) == rows
    with pytest.raises(TwigError):
        align_post._codon_bounds({"a": "---"}, 1, 0.5)
