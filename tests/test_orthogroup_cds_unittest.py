"""Exercise the Twig exporter against OrthoFinder MCL table formats."""

import csv
import gzip
import hashlib
import io
import json
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, main
from unittest.mock import patch

from twig.cli.main import main as twig
from twig.seqlab import align_calibrate
from twig.seqlab.orthogroup_cds import _build, _membership


class TestGroupCDS(TestCase):
    """Cover exact member extraction, source locks, and a clean failure path."""

    def setUp(self):  # noqa: N802
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.handoff = self.root / "inputs"
        (self.handoff / "cds").mkdir(parents=True)
        files = {
            "inventory.tsv": "assembly\tcds\tproteins\nPlant_A\tcds/Plant_A.fa\t3\nPlant_B\tcds/Plant_B.fa\t2\n",
            "protein_to_cds_mapping.tsv": (
                "assembly\tprotein_id\tcds_id\n"
                "Plant_A\tPlant_A__gene.t1\tcds1\n"
                "Plant_A\tPlant_A__gene.t2\tcds2\n"
                "Plant_A\tPlant_A__alone\tcds3\n"
                "Plant_B\tPlant_B__gene.t1\tcds1\n"
                "Plant_B\tPlant_B__gene.t2\tcds2\n"
            ),
            "cds/Plant_A.fa": ">cds1 notes retained upstream\nATG\nTAA\n>cds2\nATGTGA\n>cds3\nATGN\n",
            "cds/Plant_B.fa": ">cds1\natgtya\n>cds2\nATGCGN\n",
        }
        pins = []
        for name, bytes_as_text in files.items():
            (self.handoff / name).write_text(bytes_as_text)
            pins.append(
                f"{hashlib.sha256(bytes_as_text.encode()).hexdigest()}  {name}\n"
            )
        (self.handoff / "SHA256SUMS").write_text("".join(pins))
        self.results = self.root / "OrthoFinder"
        self.tables = self.results / "Orthogroups"
        self.tables.mkdir(parents=True)
        self.groups = self.tables / "Orthogroups.tsv"
        self.header = "Orthogroup\tPlant_B\tPlant_A\n"
        self.groups.write_text(
            self.header
            + "OG0000010\tPlant_B__gene.t1\tPlant_A__gene.t1, Plant_A__gene.t2\n"
            + "OG0000020\tPlant_B__gene.t2\t\n"
        )
        (self.tables / "Orthogroups_UnassignedGenes.tsv").write_text(
            self.header + "OG0000030\t\tPlant_A__alone\n"
        )
        self.output = self.root / "orthogroups"

    def test_exact_members(self):
        receipt = _build(self.handoff, self.results, self.output, 2)
        self.assertEqual(receipt["grouped_proteins"], 4)
        self.assertEqual(receipt["unassigned_proteins"], 1)
        self.assertEqual(receipt["groups"], 2)
        self.assertEqual(
            (self.output / "OG0000010/input.cds.fa").read_text(),
            ">Plant_A__gene.t1\nATGTAA\n"
            ">Plant_A__gene.t2\nATGTGA\n"
            ">Plant_B__gene.t1\natgtya\n",
        )
        self.assertEqual(
            (self.output / "OG0000020/input.cds.fa").read_text(),
            ">Plant_B__gene.t2\nATGCGN\n",
        )
        self.assertFalse((self.output / "OG0000030").exists())
        self.assertEqual((self.output / "orthofinder_results").resolve(), self.results)
        self.assertEqual(
            json.loads((self.output / "receipt.json").read_text()), receipt
        )
        with self.assertRaisesRegex(ValueError, "Will not overwrite"):
            _build(self.handoff, self.results, self.output, 2)

    def test_unresolved_membership_names_the_submitted_token_and_table_row(self):
        self.groups.write_text(self.header + "OG0000010\tgene_1\t\n")
        with self.assertRaisesRegex(
            ValueError, r"Orthogroups.tsv:2: OG0000010 protein 'gene_1'.*Plant_B"
        ):
            _membership(
                self.groups,
                {"Plant_A": {}, "Plant_B": {}},
                {},
                aliases={"Plant_A": {}, "Plant_B": {"gene:1": "Plant_B__gene_3a1"}},
            )

    def test_audited_parent_sidecars(self):
        directory = self.root / "parents"
        directory.mkdir()
        header = "protein_id\tsource_protein_id\tcontig\tsource_gene_id\n"
        sources = {
            "Plant_A": "Plant_A__gene.t1\tt1\tctg1\tg1\nPlant_A__gene.t2\tt2\tctg1\tg1\n",
            "Plant_B": "Plant_B__gene.t1\tt1\tctg1\tg1\nPlant_B__gene.t2\tt2\t\t\n",
        }
        for assembly, rows in sources.items():
            with gzip.open(directory / f"{assembly}.tsv.gz", "wt") as stream:
                stream.write(header + rows)
        receipt = _build(self.handoff, self.results, self.output, 2, directory, 2)
        path = "OG0000010/isoform-parents.tsv"
        sidecar = self.output / path
        self.assertEqual(
            sidecar.read_text(),
            "protein_id\tassembly\tcontig\tgene_id\n"
            "Plant_A__gene.t1\tPlant_A\tctg1\tg1\n"
            "Plant_A__gene.t2\tPlant_A\tctg1\tg1\n"
            "Plant_B__gene.t1\tPlant_B\tctg1\tg1\n",
        )
        self.assertIn(
            hashlib.sha256(sidecar.read_bytes()).hexdigest(),
            (self.output / "manifest.tsv").read_text(),
        )
        self.assertEqual(set(receipt["isoform_parent_source_sha256"]), set(sources))
        self.assertEqual(receipt["selection"]["eligible"], 1)
        with gzip.open(directory / "Plant_B.tsv.gz", "wt") as stream:
            stream.write(header)
        incomplete = self.root / "incomplete"
        with self.assertRaisesRegex(ValueError, "Missing parent entries"):
            _build(self.handoff, self.results, incomplete, 2, directory)
        self.assertFalse(incomplete.exists())

    def test_v32_mcl_tables_take_precedence_over_legacy(self):
        mcl = self.tables / "MCL_Orthogroups.tsv"
        old_unassigned = self.tables / "Orthogroups_UnassignedGenes.tsv"
        mcl_unassigned = self.tables / "MCL_Orthogroups_UnassignedGenes.tsv"
        mcl.write_bytes(self.groups.read_bytes())
        mcl_unassigned.write_bytes(old_unassigned.read_bytes())
        self.groups.write_text("unusable post-HOG table\n")
        old_unassigned.write_text("unusable post-HOG table\n")
        receipt = _build(self.handoff, self.results, self.output, 2)
        self.assertEqual(
            receipt["orthogroups_table"], "Orthogroups/MCL_Orthogroups.tsv"
        )
        self.assertEqual(
            receipt["unassigned_table"],
            "Orthogroups/MCL_Orthogroups_UnassignedGenes.tsv",
        )
        self.assertEqual(receipt["grouped_proteins"], 4)
        self.assertEqual(receipt["unassigned_proteins"], 1)

    def test_incomplete_v32_tables_do_not_mix_layouts(self):
        (self.tables / "MCL_Orthogroups.tsv").write_bytes(self.groups.read_bytes())
        with self.assertRaisesRegex(ValueError, "MCL_Orthogroups_UnassignedGenes.tsv"):
            _build(self.handoff, self.results, self.output, 2)
        self.assertFalse(self.output.exists())

    def test_duplicate_membership(self):
        with self.groups.open("a") as handle:
            handle.write("OG0000030\tPlant_B__gene.t1\t\n")
        with self.assertRaisesRegex(ValueError, "duplicate or mismatched protein"):
            _build(self.handoff, self.results, self.output, 2)
        self.assertFalse(self.output.exists())

    def test_missing_protein(self):
        self.groups.write_text(
            self.groups.read_text().replace("Plant_B__gene.t2", "Plant_B__unknown")
        )
        with self.assertRaisesRegex(ValueError, "absent from group tables"):
            _build(self.handoff, self.results, self.output, 2)
        self.assertFalse(self.output.exists())

    def test_modified_source(self):
        cds = self.handoff / "cds/Plant_B.fa"
        cds.write_text(cds.read_text().replace("atgtya", "atgcga"))
        with self.assertRaisesRegex(ValueError, "CDS checksum failed"):
            _build(self.handoff, self.results, self.output, 2)
        self.assertFalse(self.output.exists())

    def _sequence_inputs(self, include_pep=True):
        manifest = self.handoff / ("submitted.tsv" if include_pep else "cds-only.tsv")
        manifest.write_text(
            "assembly\tcds\tpep\nPlant_A\tA.cds.fa\t"
            + ("A.pep.fa" if include_pep else "")
            + "\nPlant_B\tB.cds.fa\t"
            + ("B.pep.fa" if include_pep else "")
            + "\n"
        )
        (self.handoff / "A.cds.fa").write_text(
            ">gene.t1\nATGTAA\n>gene.t2\nATGTGA\n>alone\nATGN\n"
        )
        (self.handoff / "B.cds.fa").write_text(">gene.t1\natgtya\n>gene.t2\nATGCGN\n")
        if include_pep:
            (self.handoff / "A.pep.fa").write_text(
                ">Plant_A__gene.t1\nM\n>Plant_A__gene.t2\nM\n>Plant_A__alone\nX\n"
            )
            (self.handoff / "B.pep.fa").write_text(
                ">Plant_B__gene.t1\nM\n>Plant_B__gene.t2\nM\n"
            )
        return manifest

    def test_occupancy_counts_samples_instead_of_copies(self):
        self.assertEqual(
            twig(
                f"prepare --samples {self._sequence_inputs(include_pep=False)} "
                f"--groups {self.results} --min-samples 2 -o {self.output}"
            ),
            0,
        )
        plan = self.output / "orthogroups/selection"
        receipt = json.loads((plan / "receipt.json").read_text())
        self.assertEqual(receipt["eligible"], 1)
        self.assertEqual(receipt["below_min_samples"], 1)
        self.assertIn("OG0000010", (plan / "eligible.tsv").read_text())
        self.assertIn("OG0000020", (plan / "below-min-samples.tsv").read_text())
        self.assertTrue((self.output / "orthogroups/OG0000020/input.cds.fa").exists())

    def test_calibration_uses_eligible_groups_and_reports_excluded_copies(self):
        stdout, stderr = io.StringIO(), io.StringIO()
        with redirect_stdout(stdout), redirect_stderr(stderr):
            code = twig(
                f"prepare -i {self._sequence_inputs(include_pep=False)} "
                f"-g {self.results} --min-samples 2 -o {self.output}"
            )
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(stdout.getvalue())["orthogroups"], 2)
        self.assertIn("1/2 families eligible", stderr.getvalue())
        calibration = self.root / "calibration"
        grid = self.root / "grid.tsv"
        grid.write_text(
            "setting\tmem_length\tmin_trim_length_homology_internal\n"
            "baseline\t\t\nshorter\t5\t90\n"
        )

        def mock_trial(out, og, cds, parents, setting, profile, post_options, cache):
            directory = out / og / setting
            directory.mkdir(parents=True)
            kept = cds.read_text().split(">Plant_B", 1)[0]
            (directory / "filtered.nt.fa").write_text(
                cds.read_text() if setting == "baseline" else kept
            )
            return {
                "orthogroup": og,
                "mem_length": profile["align-pre"]["mem-length"],
                "setting": setting,
                "input": str(cds),
                "stages": {"align-post": {"status": "completed"}},
            }

        with patch.object(
            align_calibrate, "_trial", side_effect=mock_trial
        ) as trials, redirect_stderr(stderr):
            self.assertEqual(
                twig(
                    f"align-calibrate -i {self.output} --sample-size 1 "
                    f"--pretrim-grid {grid} -o {calibration}"
                ),
                0,
            )
            self.assertEqual(trials.call_count, 2)
            self.assertEqual(
                {call.args[1] for call in trials.call_args_list}, {"OG0000010"}
            )
            self.assertEqual(
                trials.call_args_list[0].args[5], align_calibrate._resolve({})
            )
            self.assertEqual(
                trials.call_args_list[1].args[5],
                align_calibrate._resolve(
                    {
                        "align-pre": {
                            "mem-length": 5,
                            "min-trim-length-homology-internal": 90,
                        }
                    }
                ),
            )
        self.assertIn("Trials recorded: 2/2", stderr.getvalue())
        saved = json.loads((calibration / "recommendation.json").read_text())
        self.assertEqual(align_calibrate._rerank(calibration, 0.5), saved)
        self.assertEqual(
            align_calibrate._rerank(calibration, 1.0)["shared_codon_weight"], 1.0
        )
        comparison = calibration / "comparison.tsv"
        comparison.write_text(comparison.read_text() + "\n")
        self.assertEqual(twig(f"align-calibrate --rank-only {calibration}"), 1)
        self.assertIn(
            "OG0000010\t5\tshorter\tPlant_B__gene.t1\t0\t",
            (calibration / "copies.tsv").read_text(),
        )
        self.assertEqual(
            twig(
                f"align-calibrate --prepared {self.output} --groups OG0000020 -o {self.root / 'bad'}"
            ),
            1,
        )

    def test_explicit_mcl_tables_and_opt_in_inference(self):
        manifest = self._sequence_inputs()
        a_pep = self.handoff / "A.pep.fa"
        unassigned = self.tables / "Orthogroups_UnassignedGenes.tsv"
        command = f"prepare --samples {manifest} --groups {self.groups}"
        self.assertEqual(
            twig(f"{command} --unassigned {unassigned} -o {self.output}"), 0
        )
        first_dir = self.output / "orthogroups"
        self.assertIn(
            "Plant_A__alone\talone\treported_unassigned",
            (first_dir / "unassigned.tsv").read_text(),
        )
        inferred = self.root / "inferred"
        self.assertEqual(twig(f"{command} -o {inferred}"), 1)
        self.assertFalse(inferred.exists())
        self.assertEqual(twig(f"{command} --infer-unassigned -o {inferred}"), 0)
        second_dir = inferred / "orthogroups"
        self.assertEqual(
            (first_dir / "manifest.tsv").read_bytes(),
            (second_dir / "manifest.tsv").read_bytes(),
        )
        self.assertIn(
            "Plant_A__alone\talone\tabsent_from_group_table",
            (second_dir / "unassigned.tsv").read_text(),
        )
        a_pep.write_text(a_pep.read_text() + ">Plant_A__extra\nX\n")
        ambiguous = self.root / "unverified"
        self.assertEqual(twig(f"{command} --infer-unassigned -o {ambiguous}"), 1)
        self.assertFalse(ambiguous.exists())

    def test_minimum_coverage_applies_every_rule_to_distinct_samples(self):
        samples = self._sequence_inputs()
        coverage = self.root / "coverage.tsv"
        coverage.write_text(
            "group\tmin_samples\tsamples\nbackground\t1\t@others\nfocal\t1\tPlant_A\n"
        )
        command = f"prepare --samples {samples} --groups {self.results}"
        self.assertEqual(
            twig(f"{command} --min-samples-map {coverage} -o {self.output}"), 0
        )
        plan = self.output / "orthogroups" / "selection"
        report = json.loads((plan / "receipt.json").read_text())
        self.assertEqual(report["eligible"], 1)
        self.assertEqual(report["below_min_samples"], 1)
        self.assertEqual(
            report["coverage_groups"]["background"],
            {"min_samples": 1, "samples": ["Plant_B"]},
        )
        with (plan / "below-min-samples.tsv").open() as stream:
            rejected = next(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(rejected["orthogroup"], "OG0000020")
        self.assertEqual(json.loads(rejected["failed_coverage_groups"]), ["focal"])
        with self.assertRaises(SystemExit) as error:
            twig(
                f"{command} --min-samples 2 --min-samples-map {coverage} -o {self.root / 'conflict'}"
            )
        self.assertEqual(error.exception.code, 2)
        for name, minimum, members in (
            ("mixed", 1, "@others,Plant_B"),
            ("too_few", 2, "@others"),
        ):
            with self.subTest(name=name):
                coverage.write_text(
                    "group\tmin_samples\tsamples\nfocal\t1\tPlant_A\n"
                    f"background\t{minimum}\t{members}\n"
                )
                target = self.root / name
                self.assertEqual(
                    twig(f"{command} --min-samples-map {coverage} -o {target}"), 1
                )
                self.assertFalse(target.exists())

    def test_duplicate_source_cds(self):
        cds = self.handoff / "cds/Plant_B.fa"
        before = hashlib.sha256(cds.read_bytes()).hexdigest()
        with cds.open("a") as handle:
            handle.write(">cds1\nCCCCCC\n")
        lock = self.handoff / "SHA256SUMS"
        lock.write_text(
            lock.read_text().replace(
                before, hashlib.sha256(cds.read_bytes()).hexdigest()
            )
        )
        with self.assertRaisesRegex(ValueError, "Duplicate CDS"):
            _build(self.handoff, self.results, self.output, 2)
        self.assertFalse(self.output.exists())

    def test_prepare_generates_ids_and_reuses_them_for_grouping(self):
        samples = self.root / "raw.tsv"
        samples.write_text(
            "assembly\tgff\tcds\tpep\n"
            "Plant_A\tA.gff\tA.cds.fa\tA.pep.fa\n"
            "Plant_B\t\tB.cds.fa\tB.pep.fa\n"
        )
        (self.root / "A.gff").write_text(
            "chr1\ttest\tgene\t1\t9\t.\t+\t.\tID=g1\n"
            "chr1\ttest\tmRNA\t1\t9\t.\t+\t.\tID=t1;Parent=g1\n"
            "chr1\ttest\tCDS\t1\t6\t.\t+\t0\tID=cds1;Parent=t1;protein_id=P1\n"
            "chr1\ttest\tmRNA\t2\t9\t.\t+\t.\tID=t2;Parent=g1\n"
            "chr1\ttest\tCDS\t2\t7\t.\t+\t0\tID=cds2;Parent=t2;protein_id=P2\n"
        )
        (self.root / "A.cds.fa").write_text(">cds1\nATGTAA\n>cds2\nATGTGA\n")
        (self.root / "A.pep.fa").write_text(">P1 retained description\nM\n>P2\nM\n")
        (self.root / "B.cds.fa").write_text(">P1\nATGTGA\n>P2\nATGTAA\n")
        (self.root / "B.pep.fa").write_text(">P1\nM\n>P2\nM\n")
        first = self.root / "prepared-samples"
        self.assertEqual(twig(f"prepare --samples {samples} -o {first}"), 0)
        receipt = json.loads((first / "prepare.json").read_text())
        self.assertEqual(
            receipt["command"],
            ["twig", "prepare", "--samples", str(samples), "-o", str(first)],
        )
        self.assertTrue(receipt["started_at"].endswith("+00:00"))
        self.assertGreaterEqual(receipt["elapsed_seconds"], 0)
        self.assertIn(">Plant_A__P1\nM\n", (first / "pep/Plant_A.fa").read_text())
        self.assertIn(">Plant_B__P1\nM\n", (first / "pep/Plant_B.fa").read_text())
        with gzip.open(first / "protein-to-source.tsv.gz", "rt") as handle:
            self.assertIn(
                "Plant_A__P1\tPlant_A\tP1\tcds1\tt1\tPlant_A__g1\tg1\tP1 retained description",
                handle.read(),
            )
        parent_receipt = json.loads(
            (first / "isoform-parents/receipt.json").read_text()
        )
        self.assertTrue(
            ((first / "isoform-parents") / parent_receipt["crosswalk"]).is_file()
        )

        groups = self.root / "new-groups.tsv"
        groups.write_text(
            "orthogroup\tassembly\tprotein_id\n"
            "Twig_1\tPlant_A\tPlant_A__P1\n"
            "Twig_1\tPlant_B\tPlant_B__P1\n"
            "Twig_2\tPlant_B\tPlant_B__P2\n"
            "\tPlant_A\tPlant_A__P2\n"
        )
        command = f"prepare --samples {samples} --groups {groups} --batches 2"
        self.assertEqual(twig(f"{command} -o {self.output}"), 0)
        parallel = self.root / "parallel"
        self.assertEqual(twig(f"{command} --workers 2 -o {parallel}"), 0)
        # The scoped source, evidence, alignment, and selection files should
        # all be bit-identical to the serial outputs.
        serial_files = sorted(
            path.relative_to(self.output)
            for path in self.output.rglob("*")
            if path.is_file() and path.name != "prepare.json"
        )
        parallel_files = sorted(
            path.relative_to(parallel)
            for path in parallel.rglob("*")
            if path.is_file() and path.name != "prepare.json"
        )
        self.assertEqual(serial_files, parallel_files)
        for relative in serial_files:
            self.assertEqual(
                (self.output / relative).read_bytes(),
                (parallel / relative).read_bytes(),
                relative,
            )
        self.assertEqual(
            (self.output / "orthogroups/Twig_1/input.cds.fa").read_text(),
            ">Plant_A__P1\nATGTAA\n>Plant_B__P1\nATGTGA\n",
        )
        self.assertIn(
            "Plant_A__P1\tPlant_A\tchr1\tg1",
            (self.output / "orthogroups/Twig_1/isoform-parents.tsv").read_text(),
        )
        submitted = self.root / "submitted.tsv"
        submitted.write_text(
            samples.read_text()
            .replace("A.pep.fa", str(first / "pep/Plant_A.fa"))
            .replace("B.pep.fa", str(first / "pep/Plant_B.fa"))
        )
        exact = self.root / "exact"
        self.assertEqual(
            twig(f"prepare --samples {submitted} --groups {groups} -o {exact}"), 0
        )
        self.assertEqual(
            (exact / "orthogroups/Twig_1/input.cds.fa").read_bytes(),
            (self.output / "orthogroups/Twig_1/input.cds.fa").read_bytes(),
        )
        with (self.root / "A.gff").open("a") as stream:
            stream.write(
                "chr1\ttest\tCDS\t2\t7\t.\t+\t0\tID=cds2;Parent=t2;protein_id=P1\n"
            )
        review = self.root / "review"
        self.assertEqual(twig(f"prepare --samples {samples} -o {review}"), 0)
        self.assertIn(
            "Plant_A__P1\tP1\tmultiple_cds_candidates",
            (review / "id-link-review.tsv").read_text(),
        )
        self.assertIn(">Plant_A__P1", (review / "pep/Plant_A.fa").read_text())
        self.assertNotIn("Plant_A__P1", (review / "protein-to-cds.tsv").read_text())
        blocked = self.root / "blocked"
        self.assertEqual(
            twig(f"prepare --samples {samples} --groups {groups} -o {blocked}"), 1
        )
        self.assertFalse(blocked.exists())

    def test_provider_header_conventions_use_annotation_or_embedded_accession(self):
        manifest = self.root / "provider.tsv"
        manifest.write_text(
            "assembly\tcds\tpep\tgff\nPlant\tprovider.cds.fa\tprovider.pep.fa\tprovider.gff\n"
        )
        (self.root / "provider.cds.fa").write_text(
            ">A.1\nATGTAA\n>Z_T001\nATGTAA\n>lcl|chr_cds_XP_1.1_1\nATGTAA\n>bad\nATGTAA\n"
        )
        (self.root / "provider.pep.fa").write_text(
            ">A.1.p\nM\n>Z_P001\nM\n>XP_1.1\nM\n>bad.p\nM\n"
        )
        (self.root / "provider.gff").write_text(
            "chr\ttest\tgene\t1\t30\t.\t+\t.\tID=gene1\n"
            "chr\ttest\tmRNA\t1\t6\t.\t+\t.\tID=t1;Name=A.1;Parent=gene1\n"
            "chr\ttest\tCDS\t1\t6\t.\t+\t0\tParent=t1\n"
            "chr\ttest\tmRNA\t10\t15\t.\t+\t.\tID=t2;Name=Z_T001;Parent=gene1\n"
            "chr\ttest\tCDS\t10\t15\t.\t+\t0\tParent=t2\n"
        )
        self.assertEqual(twig(f"prepare --samples {manifest} -o {self.output}"), 0)
        mapping = (self.output / "protein-to-cds.tsv").read_text()
        self.assertIn("Plant__A.1.p\tA.1", mapping)
        self.assertIn("Plant__Z_5fP001\tZ_T001", mapping)
        self.assertIn("Plant__XP_5f1.1\tlcl|chr_cds_XP_1.1_1", mapping)
        self.assertIn(
            "Plant__bad.p\tbad.p\tno_matching_cds",
            (self.output / "id-link-review.tsv").read_text(),
        )


if __name__ == "__main__":
    main()


def test_coverage_map_accepts_old_column_names(tmp_path):
    from twig.seqlab.orthogroup_cds import _coverage_rules

    rule = tmp_path / "rules.tsv"
    rule.write_text("group\tmin_samples\tsamples\nfocal\t1\tA\n")
    new = tmp_path / "new.tsv"
    new.write_text("group\tmin_samples\tsamples\nfocal\t1\tA\n")
    assert _coverage_rules(rule, ["A", "B"])[0] == _coverage_rules(new, ["A", "B"])[0]
