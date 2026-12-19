"""Check independent family alignment and native placement evidence for rescue models."""

import csv

import pytest

from twig.review.live import _LiveReview
from twig.review.packet import _cases
from twig.review.rescue_placement import _ConservedIntervals
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json, digest_file

from test_live_review import G1, _args, _completed


def _table(path, columns, rows):
    with path.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(columns.split())
        writer.writerows(rows)


@pytest.fixture
def evidence(tmp_path):
    args = _args(tmp_path)
    root = args.align[0]
    nt = _completed(root, G1)
    args.rescue = tmp_path / "rescue"
    model_dir = args.rescue / G1 / "Target"
    model_dir.mkdir(parents=True)
    models = [
        dict(
            kind="projected", model=1, contig="unplaced", strand="+", exons=[[6, 586]]
        ),
        dict(
            kind="released",
            model="g1",
            contig="chr1",
            strand="-",
            exons=[[9, 60], [100, 180]],
        ),
    ]
    _atomic_json(model_dir / "candidates.json", models)
    _atomic_json(model_dir / "chains.json", [])
    _table(
        args.rescue / "comparison.tsv",
        "family assembly kind model status retained shared_codons codon_columns shared_in_source_frame",
        [
            (G1, "Target", "projected", "1", "completed", "True", "187", "207", "176"),
            (G1, "Target", "released", "g1", "completed", "True", "184", "207", "184"),
        ],
    )
    _atomic_json(
        args.rescue / "rescue.json",
        dict(
            baseline_sha256=digest_file(root / "run.json"),
            status="completed",
            max_genomic_candidates=2,
            comparison_sha256=digest_file(args.rescue / "comparison.tsv"),
            chain_reports=[
                dict(
                    family=G1,
                    assembly="Target",
                    path=str((model_dir / "chains.json").relative_to(args.rescue)),
                    sha256=digest_file(model_dir / "chains.json"),
                    genome_sha256="a" * 64,
                    candidates_sha256=digest_file(model_dir / "candidates.json"),
                    family_sha256=digest_file(nt.parent / "family.json"),
                )
            ],
        ),
    )
    trace = tmp_path / "trace"
    (trace / "Target").mkdir(parents=True)
    _atomic_json(trace / "Target/inputs.json", dict(genome_sha256="a" * 64))
    _table(
        trace / "tested-anchors.tsv",
        "neighborhood assembly focal",
        [
            ("source", "A", "copy"),
            ("self", "Target", "copy"),
            ("unrelated", "X", "A__copy"),
        ],
    )
    _table(
        trace / "intervals.tsv",
        "neighborhood assembly anchor_status contig start1 end1 ambiguous_bases",
        [
            (name, "Target", "resolved", "chr1", 10, 180, 0)
            for name in ["source", "self", "unrelated"]
        ],
    )
    _table(
        trace / "genomic-hits.tsv",
        "neighborhood assembly contig start1 end1 strand identity query_coverage",
        [("source", "Target", "chr1", 10, 180, "-", 0.91, 0.99)],
    )
    _seal(trace)
    return args, trace


def _seal(trace):
    files = [p for p in trace.rglob("*") if p.is_file() and p.name != "run.json"]
    _atomic_json(
        trace / "run.json",
        dict(
            settings=dict(min_identity=40, min_coverage=65),
            checksums={str(p.relative_to(trace)): digest_file(p) for p in files},
        ),
    )


def test_models_in_live_review_and_packet(evidence):
    args, trace = evidence

    def inspect():
        session = _LiveReview(args)
        session._refresh()
        data, version, _ = session._context(G1, [])
        return data["families"][G1], version

    item, version = inspect()
    assert {r["genomic_placement"]["status"] for r in item["rescue_models"]} == {
        "unassessed"
    }
    args.conserved_neighborhoods = trace
    item, updated = inspect()
    released, projection = item["rescue_models"]
    assert (
        updated != version
        and len(item["seqs"]) == 5
        and item["family"]["decision"] == "baseline"
    )
    assert projection["family_homology"]["shared_codons"] == 187
    assert projection["family_homology"]["status"] == "shared_codons_observed"
    assert projection["genomic_placement"]["reason"] == "outside_resolved_brackets"
    assert projection["genomic_placement"]["status"] == "placement_conflict"
    assert released["genomic_placement"]["status"] == "supported"
    assert released["genomic_placement"]["tested"] == 1
    assert released["genomic_placement"]["matching_brackets"] == ["source"]
    packet = next(_cases(G1, item, {}, "receipt", updated))
    assert packet["evidence"]["rescue_models"] == item["rescue_models"]
    args.conserved_neighborhoods = None
    assert inspect()[1] == updated
    with (trace / "intervals.tsv").open("a") as f:
        f.write("\n")
    with pytest.raises(TwigError, match="Stale evidence"):
        inspect()


def test_missing_flank_preserves_homology_candidates(evidence):
    args, trace = evidence
    intervals = trace / "intervals.tsv"
    intervals.write_text(
        intervals.read_text().replace("\tresolved\t", "\tmissing_one_anchor\t")
    )
    _seal(trace)
    args.conserved_neighborhoods = trace
    session = _LiveReview(args)
    session._refresh()
    data, version, _ = session._context(G1, [])
    family = data["families"][G1]
    models = family["rescue_models"]
    assert [m["model"] for m in models] == ["1", "g1"]
    assert all(
        m["genomic_placement"]["status"] == "insufficient_flank_evidence"
        for m in models
    )
    assert [m["family_homology"]["shared_codons"] for m in models] == [187, 184]
    assert family["family"]["decision"] == "baseline"
    assert (
        next(_cases(G1, family, {}, "receipt", version))["evidence"]["rescue_models"]
        == models
    )


def test_competitors_strand_bounds_and_assembly(evidence):
    _, trace = evidence
    with (trace / "genomic-hits.tsv").open("a") as f:
        f.write("source\tTarget\tchr1\t128\t174\t+\t0.9\t0.8\n")
    _seal(trace)
    evidence_map = _ConservedIntervals(trace, {})

    def status(a, b, strand="-", genome="a" * 64, source="A__copy"):
        model = dict(contig="chr1", strand=strand, exons=[[a, b]])
        return evidence_map._placement("Target", model, [source], genome)["reason"]

    assert status(9, 180) == "competing_genomic_hits"
    assert status(8, 180) == "outside_resolved_brackets"
    assert status(9, 180, "+") == "inside_bracket_without_matching_genomic_hit"
    assert status(9, 180, genome="b" * 64) == "target_assembly_unverified"
    assert status(9, 180, source="Z__copy") == "no_cross_species_family_brackets"


def test_failed_or_unreplayed_trial(evidence):
    from twig.review.rescue_placement import _homology

    for status, retained, shared, expected in [
        ("completed", "False", "0", "unresolved"),
        ("unresolved", "", "", "unassessed"),
    ]:
        result = _homology(
            dict(
                status=status, retained=retained, shared_codons=shared, codon_columns=""
            )
        )
        assert result["status"] == expected
        assert result["retained"] == (False if retained else None)
