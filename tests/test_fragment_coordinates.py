"""Project fragment decisions through real validated assemblies on either strand."""

import json
from contextlib import closing

import pytest

from twig.cli.subcommands import get_parser_prepare
from twig.locus.cli import get_parser_locus_validate
from twig.locus.locus_validate import run_locus_validate
from twig.seqlab.fragment_coordinates import _open_index, _project_fragments
from twig.seqlab.prepare import _prepare
from twig.utils import TwigError


@pytest.mark.parametrize(
    "strand, expected", [("+", [[3, 4], [9, 11]]), ("-", [[13, 14], [6, 8]])]
)
def test_prepare_verified_interval_and_wrong_reference(tmp_path, strand, expected):
    genome, gff, cds, pep = [
        tmp_path / f for f in ("plant.fa", "models.gff", "cds.fa", "protein.fa")
    ]
    genome.write_text(
        ">chr\n"
        + ("ATGTGGGGGAATTTTAA" if strand == "+" else "TTAAAATTCCCCCACAT")
        + "\n"
    )
    spans = [(1, 4, 0), (10, 17, 2)] if strand == "+" else [(1, 8, 2), (14, 17, 0)]
    gff.write_text(
        f"chr\tt\tgene\t1\t17\t.\t{strand}\t.\tID=gene\nchr\tt\tmRNA\t1\t17\t.\t{strand}\t.\tID=g1;Parent=gene\n"
        + "".join(
            f"chr\tt\tCDS\t{a}\t{b}\t.\t{strand}\t{phase}\tParent=g1\n"
            for a, b, phase in spans
        )
    )
    seq = "ATGTAATTTTAA"
    cds.write_text(f">g1\n{seq}\n")
    pep.write_text(">g1\nM*F*\n")
    row = dict(
        sample_id="Plant",
        specimen_id="one",
        assembly_release="a",
        annotation_release="b",
        compartment="nuclear",
        genetic_code=1,
        genome=str(genome),
        gff=str(gff),
        cds=str(cds),
        pep=str(pep),
    )
    manifest = tmp_path / "validate.json"
    manifest.write_text(json.dumps({"schema_version": 1, "samples": [row]}))
    bundle = run_locus_validate(
        get_parser_locus_validate().parse_args(
            ["--manifest", str(manifest), "-o", str(tmp_path / "audit")]
        )
    )
    samples = tmp_path / "samples.tsv"
    samples.write_text(
        "assembly\tgenome\tgff\tcds\tpep\tvalidation_manifest\n"
        + "\t".join(
            map(str, ["Plant", genome, gff, cds, pep, bundle / "manifest.json"])
        )
        + "\n"
    )
    args = get_parser_prepare().parse_args(
        ["--samples", str(samples), "-o", str(tmp_path / "prepared")]
    )
    _prepare(args)
    pin = json.loads((args.output / "prepare.json").read_text())[
        "validated_coordinates"
    ]
    with closing(_open_index(args.output, pin)) as db:
        out = [{"kind": "left", "interval": [3, 6]}]
        _project_fragments(db, "Plant", "Plant__g1", seq, out)
        info = out[0]["own_genome"]
        assert info["segments"] == expected and info["model_integrity"] == "disrupted"
        assert info["splice_read_support"] == "unassessed"
        assert info["terminal_intron"] == ([4, 9] if strand == "+" else [8, 13])
        _project_fragments(db, "Plant", "Plant__g1", "ATGAAATTTTAA", out)
        assert out[0]["own_genome"]["status"] == "unassessed"
        _project_fragments(db, "Other", "Other__g1", seq, out)
        assert out[0]["own_genome"]["reason"] == "no_model"
    genome.write_text(genome.read_text() + "\n")
    args.output = tmp_path / "retry"
    with pytest.raises(TwigError, match="genome or GFF differs"):
        _prepare(args)


def test_ambiguous_parent_and_phase_offset(tmp_path):
    import sqlite3

    from twig.seqlab.fragment_coordinates import _compact_model
    from twig.utils.provenance_schema import digest_file

    compact = _compact_model(
        dict(
            source_sequence_id="m1",
            extraction_consistency="consistent_under_convention",
            model_integrity="partial",
            entity={"location": {"contig": "chr", "strand": "+"}},
            reconstructed_raw_CDS="AATGTTT",
            reconstructed_phase_adjusted_CDS="ATGTTT",
            features=[dict(start=10, end=17, contig="chr", strand="+")],
        )
    )
    path = tmp_path / "idx"
    with closing(sqlite3.connect(path)) as db, db:
        db.execute("CREATE TABLE names (assembly, alias, model)")
        db.execute("CREATE TABLE models (model INTEGER PRIMARY KEY, data TEXT)")
        db.execute("INSERT INTO models VALUES (1,?)", (json.dumps(compact),))
        db.execute(
            "INSERT INTO models VALUES (2,?)", (json.dumps({**compact, "model": "m2"}),)
        )
        db.executemany(
            "INSERT INTO names VALUES ('A',?,?)",
            [("m1", 1), ("shared", 1), ("shared", 2)],
        )
        proposed = [dict(interval=[0, 3])]
        _project_fragments(db, "A", "A__m1", "ATGTTT", proposed)
        assert proposed[0]["own_genome"]["segments"] == [[11, 14]]
        _project_fragments(db, "A", "A__shared", "AATGTTT", proposed)
        assert proposed[0]["own_genome"]["reason"] == "ambiguous_model"
    pin = dict(path=path.name, sha256=digest_file(path))
    path.write_bytes(path.read_bytes() + b"x")
    with pytest.raises(TwigError, match="index changed"):
        _open_index(tmp_path, pin)
