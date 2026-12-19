"""Native gene assignments take precedence over external representative evidence."""

import csv
import gzip
import io
import json
from argparse import Namespace
from pathlib import Path

import pytest

from twig.review.live import _LiveReview
from twig.review.representatives import _representative_events, _representatives
from twig.review.session import _history
from twig.seqlab.isoform_map import _write_sample
from twig.utils import TwigError
from twig.utils.provenance_schema import digest_file


def test_native_gff_distinct_loci_retained(tmp_path):
    group = "OG0000001"
    align, session = tmp_path / "align", tmp_path / "session"
    work = align / "twig-post" / group
    work.mkdir(parents=True)
    session.mkdir()
    (align / "run.json").write_text(
        json.dumps({"signature": {"groups": [group], "coverage": {"min_samples": 4}}})
    )
    # Trinity-like names deliberately satisfy the former collapse heuristic.
    copies = ["TRINITY_DN1_c0_g1_i1.p1", "TRINITY_DN1_c0_g1_i2.p1"]
    gff = tmp_path / "native.gff3"
    features, queries = [], []
    for i, p in enumerate(copies):
        start, end = 1 + 300 * i, 60 + 300 * i
        gene = f"gene{i+1}"
        for kind, attr in [
            ("gene", f"ID={gene}"),
            ("mRNA", f"ID={p};Parent={gene}"),
            ("CDS", f"Parent={p};protein_id={p}"),
        ]:
            features.append(
                f"chr1\t.\t{kind}\t{start}\t{end}\t.\t+\t{0 if kind=='CDS' else '.'}\t{attr}"
            )
        queries.append((p, p, p, p, gene))
    gff.write_text("\n".join(features) + "\n")
    _write_sample("Native", gff, queries, tmp_path, csv.writer(io.StringIO()))
    parents = (
        align
        / "twig-pre"
        / group
        / "pre.nt.fa.provenance"
        / "run"
        / "isoform-parents.tsv"
    )
    parents.parent.mkdir(parents=True)
    with gzip.open(tmp_path / "Native.tsv.gz", "rt") as stream, parents.open(
        "w"
    ) as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["protein_id", "assembly", "contig", "gene_id"])
        for row in csv.DictReader(stream, delimiter="\t"):
            writer.writerow(
                [row["protein_id"], "Native", row["contig"], row["source_gene_id"]]
            )
    assembly = {p: "Native" for p in copies}
    assembly.update({f"T{i}__p": f"T{i}" for i in range(4)})
    fasta = "".join(
        f">{p}\n" + ("AAA" if t == "Native" else "GCT") * 20 + "\n"
        for p, t in assembly.items()
    )
    cds, nt = tmp_path / "original.fa", work / "filtered.nt.fa"
    cds.write_text(fasta)
    nt.write_text(fasta)
    spec = work / "inputs.json"
    spec.write_text(json.dumps({"cds": str(cds), "parents": str(parents)}))
    files = {str(p.relative_to(align)): digest_file(p) for p in (parents, spec, nt)}
    (work / "family.json").write_text(
        json.dumps(
            dict(
                inputs=dict(
                    cds_sha256=digest_file(cds), parent_sha256=digest_file(parents)
                ),
                files=files,
                family=[
                    group,
                    "completed",
                    "eligible",
                    6,
                    6,
                    str(nt.relative_to(align)),
                    digest_file(nt),
                ],
                copies=[
                    [group, p, t, "retained", "retained"] for p, t in assembly.items()
                ],
            )
        )
    )
    placements = tmp_path / "placements.tsv"
    with placements.open("w") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(
            "family pid assembly disposition gene protein chrom strand gstart gend protein_scov".split()
        )
        for p in copies:
            writer.writerow(
                [
                    group,
                    p,
                    "Native",
                    "concordant_unique",
                    "foreignGene",
                    "foreignPep",
                    "chrX",
                    "+",
                    1,
                    60,
                    1.0,
                ]
            )
    live = _LiveReview(
        Namespace(
            align=[align],
            session=session,
            groups=None,
            trees=[],
            genetic_code=1,
            placements=placements,
        )
    )
    queue = live._queue([])
    family = live._context(group, [])[0]["families"][group]
    a, b = copies
    assert set(copies) <= set(family["overview"]["flagged_ids"])
    assert family["seqs"][a] == family["seqs"][b] == "AAA" * 20
    assert (
        family["markers"][a]["Original CDS"]["unambiguous_sha256"]
        == family["markers"][b]["Original CDS"]["unambiguous_sha256"]
    )
    assert [family["source_parents"][p] for p in copies] == [
        dict(kind="gff", contig="chr1", gene=g) for g in ("gene1", "gene2")
    ]
    assert family["representatives"] == []
    with pytest.raises(TwigError):
        _representative_events(
            group, {"proposal": "stale", "target": a}, family["representatives"]
        )
    # Check the actual published tips in the disposable fixture, without saving a choice.
    output = Path(live._publish(queue, [], "test")["path"])
    path = next(output.rglob("*.fa"))
    assert set(copies) <= {
        line[1:].split()[0]
        for line in path.read_text().splitlines()
        if line.startswith(">")
    }
    assert _history(live.db) == []
    # Same-locus splice forms can be proposed. Missing parentage and reused identifiers
    # on a second contig must never re-enable a sequence-name or external-hit fallback.
    parent = family["source_parents"][b]
    parent["gene"] = "gene1"
    assert not _representatives(
        family, {}, {}
    )  # The independent alignment warning still applies.
    family["exceptions"] = []
    assert _representatives(family, {}, {})[0]["members"] == copies
    parent["contig"] = "chr2"
    assert not _representatives(family, {}, {})
    parent.update(contig="", gene="")
    assert not _representatives(family, {}, {})
    del family["source_parents"][b]
    assert not _representatives(family, {}, {})
