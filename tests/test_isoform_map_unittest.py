"""Exercise GFF parent resolution through the public CLI input options."""

import csv
import gzip
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from twig.cli.main import main
from twig.seqlab.isoform_naming import groups_from_parent_map


def _feature(contig, kind, start, end, attributes, strand="+"):
    return f"{contig}\tsource\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{attributes}\n"


class TestIsoformMap(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.gff = self.root / "A.gff3"
        self.gtf = self.root / "B.gtf.gz"
        self.manifest = self.root / "samples.tsv"
        self.crosswalk = self.root / "proteins.tsv.gz"
        self.gff.write_text(
            "##gff-version 3\n"
            + _feature("chr1", "CDS", 1, 30, "ID=cds-P1;Parent=t1;protein_id=P1")
            + _feature("chr1", "mRNA", 1, 40, "ID=t1;Parent=gene%2C1")
            + _feature("chr1", "gene", 1, 70, "ID=gene%2C1")
            + _feature("chr1", "mRNA", 11, 60, "ID=t2;Parent=gene%2C1")
            + _feature("chr1", "CDS", 11, 60, "ID=cds-P2;Parent=t2;protein_id=P2")
            + _feature("chr2", "gene", 1, 60, "ID=gene%2C1")
            + _feature("chr2", "CDS", 1, 60, "ID=cds-P3;Parent=gene%2C1;protein_id=P3")
            + _feature("chr1", "gene", 105, 120, "ID=fragment")
            + _feature("chr1", "gene", 140, 150, "ID=fragment")
            + _feature(
                "chr1", "CDS", 105, 120, "ID=cds-P4;Parent=fragment;protein_id=P4"
            )
            + _feature(
                "chr1", "CDS", 140, 150, "ID=cds-P5;Parent=fragment;protein_id=P5"
            )
            + _feature(
                "chr1", "CDS", 150, 160, "ID=cds-P6;Parent=phantom;protein_id=P6"
            )
            + "##FASTA\n>chr1\nAAAA\n"
        )
        with gzip.open(self.gtf, "wt") as stream:
            stream.write(
                _feature("chr1", "CDS", 1, 9, 'gene_id "other"; transcript_id "TX";')
            )
        self.manifest.write_text("assembly\tgff\nA\tA.gff3\nB\tB.gtf.gz\n")
        self.header = "exported_protein_id\tassembly\tsource_protein_id\tsource_cds_id\tsource_transcript_id\tsource_gene_id\n"
        self.rows = (
            "A__one\tA\tP1\t\t\t\n",
            "A__two\tA\tP2\t\t\t\n",
            "A__three\tA\tP3\tlcl|chr2_cds_P3_1\t\t\n",
            "A__four\tA\tP4\t\t\t\n",
            "A__five\tA\tP5\t\t\t\n",
            "A__six\tA\tP6\t\t\t\n",
            "A__conflict\tA\tP3\t\tt1\t\n",
            "B__one\tB\tP10\t\tTX\t\n",
            "Out__one\tOut\toutgroup\t\t\t\n",
        )
        self._write_crosswalk(self.rows)

    def _write_crosswalk(self, rows):
        with gzip.open(self.crosswalk, "wt") as stream:
            stream.write(self.header + "".join(rows))

    def _run(self, output, options):
        return main(
            f"prepare parents {options} --protein-crosswalk {self.crosswalk} -o {output}"
        )

    def test_annotation_inputs_produce_identical_maps(self):
        manifest_run = self.root / "manifest-maps"
        flag_run = self.root / "flag-maps"
        self.assertEqual(self._run(manifest_run, f"--samples {self.manifest}"), 0)
        self.assertEqual(
            self._run(flag_run, f"--gff A={self.gff} --gff B={self.gtf}"), 0
        )
        for name in ("A.tsv.gz", "B.tsv.gz", "unresolved.tsv"):
            self.assertEqual(
                (manifest_run / name).read_bytes(), (flag_run / name).read_bytes()
            )
        with gzip.open(manifest_run / "A.tsv.gz", "rt") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(
            [(r["contig"], r["source_gene_id"]) for r in rows[:3]],
            [
                ("chr1", "gene,1"),
                ("chr1", "gene,1"),
                ("chr2", "gene,1"),
            ],
        )
        generic_map = self.root / "parent-map.tsv"
        generic_map.write_text(
            "protein_id\tassembly\tcontig\tgene_id\n"
            + "".join(
                f"{r['protein_id']}\tA\t{r['contig']}\t{r['source_gene_id']}\n"
                for r in rows
            )
        )
        groups, evidence = groups_from_parent_map(
            [r["protein_id"] for r in rows], generic_map
        )
        self.assertIn(["A__one", "A__two"], groups.values())
        for identifier in ["A__three", "A__four", "A__five", "A__six", "A__conflict"]:
            self.assertIn([identifier], groups.values())
        self.assertEqual(evidence["A__four"], "unresolved_parent")
        with (manifest_run / "unresolved.tsv").open() as stream:
            unresolved = {
                row["protein_id"]: row for row in csv.DictReader(stream, delimiter="\t")
            }
        self.assertEqual(unresolved["A__four"]["reason"], "disjoint_gene_features")
        self.assertEqual(
            json.loads(unresolved["A__four"]["gene_intervals"]),
            [[105, 120, "+"], [140, 150, "+"]],
        )
        self.assertEqual(unresolved["A__six"]["reason"], "no_gff_parent")
        self.assertEqual(
            unresolved["A__conflict"]["reason"], "conflicting_parent_evidence"
        )
        with gzip.open(flag_run / "B.tsv.gz", "rt") as stream:
            self.assertIn("B__one\tP10\tchr1\tother\n", stream.read())

    def test_rejects_duplicates_and_preserves_existing_output(self):
        output = self.root / "out"
        self._write_crosswalk([*self.rows, self.rows[0]])
        self.assertEqual(self._run(output, f"--samples {self.manifest}"), 1)
        self.assertFalse(output.exists())
        self._write_crosswalk(self.rows)
        self.assertEqual(self._run(output, f"--gff A={self.gff} --gff A={self.gff}"), 1)
        self.assertFalse(output.exists())
        self.assertEqual(self._run(output, f"--samples {self.manifest}"), 0)
        marker = output / "marker"
        marker.touch()
        self.assertEqual(self._run(output, f"--samples {self.manifest}"), 1)
        self.assertTrue(marker.exists())


if __name__ == "__main__":
    unittest.main()
