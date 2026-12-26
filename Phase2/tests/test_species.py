"""Synthetic GEO registrations only. No project accessions or live downloads."""
import gzip
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import geo_species
import ingest


class SpeciesChecks(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        folder = Path(temp.name)
        self.meta = folder/"family.soft"
        self.matrix = folder/"no_species_label.tsv"
        self.out = folder/"filtered.tsv.gz"
        self.declaration = "Supplementary_files_format_and_content: Ensembl gene ID, raw counts"
        self.mixed = ("!Sample_organism_ch1 = Mus musculus\n!Sample_taxid_ch1 = 10090\n"
                      "!Sample_organism_ch1 = Homo sapiens\n!Sample_taxid_ch1 = 9606\n")
        self.registration = ("^SERIES = GSE800\n"
                             "!Series_overall_design = 4 biological samples with technical replicates\n"
                             "^PLATFORM = GPL89\n!Platform_organism = Mus musculus\n"
                             "!Platform_taxid = 10090\n!Platform_organism = Homo sapiens\n"
                             "!Platform_taxid = 9606\n")
        for number, title, taxa in [(10, "tumor_Rep_1", self.mixed), (11, "tumor_Rep_2", self.mixed),
                                    (12, "single", "!Sample_taxid_ch1 = 9606\n"),
                                    (13, "donor", "!Sample_taxid_ch1 = 10090\n"),
                                    (14, "other", "!Sample_taxid_ch1 = 10090\n")]:
            self.registration += (f"^SAMPLE = GSM{number}\n!Sample_title = {title}\n"
                                  f"{taxa}!Sample_platform_id = GPL89\n"
                                  f"!Sample_data_processing = {self.declaration}\n")
        self.meta.write_text(self.registration)
        self.table = ("gene_id\tsingle\tdonor\tGSM11\tdonor\ttumor_Rep_1\n"
                      "ENSMUSG00000000101\t5\t29\t1\t17\t8\n"
                      "ENSMUSG00000000102\t2\t25\t9\t97\t2\n"
                      "ENSMUSG00000000103.1\t7\t3\t6\t1\t3\n")
        self.matrix.write_text(self.table)

    def prepare(self, target="mouse"):
        return geo_species.prepare(self.matrix, self.meta, self.out, target)

    def test_two_species_repeated_header_and_technical_uncertainty(self):
        self.assertTrue(geo_species.is_mixed(self.meta))
        info = self.prepare()
        self.assertEqual(info["unit_hint"], "counts")
        self.assertTrue(info["descriptive_only"])
        self.assertEqual(info["unmatched"], ["GSM13", "GSM14"])
        self.assertEqual(info["replicate_labels"], ["GSM11", "GSM10"])
        self.assertEqual(info["technical_replicates"], "mentioned")
        self.assertEqual(info["biological_samples"], 4)
        self.assertIn("技术重复", info["note"])
        self.assertEqual([r["column"] for r in info["excluded"]], [2, 3, 5])
        self.assertEqual([r["total"] for r in info["excluded"]], [14, 57, 115])
        loaded = ingest.load(self.out, self.meta)
        self.assertEqual(loaded["samples"], ["GSM11", "GSM10"])
        self.assertEqual(loaded["qc"]["match_counts"], {"matched": 2})
        self.assertEqual(loaded["X"].tolist(), [[1, 8], [9, 2], [6, 3]])
        self.assertEqual(info["sha256"], hashlib.sha256(self.out.read_bytes()).hexdigest())
        self.assertEqual(info["matrix_sha256"], hashlib.sha256(self.matrix.read_bytes()).hexdigest())
        json.dumps(info, allow_nan=False)

    def test_human_gene_axis_and_reordered_gsms(self):
        self.matrix.write_text(self.table.replace("ENSMUSG", "ENSG"))
        info = self.prepare("human")
        self.assertEqual([r["accession"] for r in info["selected"]], ["GSM12", "GSM11", "GSM10"])
        self.assertEqual([r["total"] for r in info["selected"]], [14, 16, 13])
        self.assertEqual(ingest.load(self.out, self.meta)["qc"]["match_counts"], {"matched": 3})
        first = self.out.read_bytes()
        with self.assertRaises(OSError):
            self.prepare("human")
        self.assertEqual(self.out.read_bytes(), first)
        self.out = self.out.with_name("second.tsv.gz")
        self.assertEqual(info["sha256"], self.prepare("human")["sha256"])

    def test_series_matrix_repeated_channel_fields(self):
        self.meta.write_bytes(gzip.compress((
            "!Series_geo_accession\tGSE800\n!Sample_geo_accession\tGSM10\tGSM11\n"
            "!Sample_title\ttumor_Rep_1\ttumor_Rep_2\n"
            '!Sample_organism_ch1\t"Mus musculus"\t"Mus musculus"\n'
            '!Sample_organism_ch1\t"Homo sapiens"\t"Homo sapiens"\n'
            "!Sample_taxid_ch1\t10090\t10090\n!Sample_taxid_ch1\t9606\t9606\n"
            f"!Sample_data_processing\t{self.declaration}\t{self.declaration}\n").encode()))
        self.assertTrue(geo_species.is_mixed(self.meta))
        info = self.prepare()
        self.assertEqual(info["technical_replicates"], "unknown")
        self.assertEqual([r["taxids"] for r in info["selected"]], [["10090", "9606"]]*2)
        self.assertEqual(ingest.load(self.out, self.meta)["samples"], ["GSM11", "GSM10"])

    def test_opt_in_and_detection_excludes_unrelated_prose(self):
        for target in (None, "auto", "", "both", "human"):
            with self.subTest(target=target), self.assertRaises(ValueError):
                self.prepare(target)
            self.assertFalse(self.out.exists())
        self.meta.write_text("!Sample_title\tHomo sapiens\tMus musculus\n!Sample_taxid_ch1\t9606\t9606\n")
        self.assertFalse(geo_species.is_mixed(self.meta))
        self.meta.write_text("!Series_platform_taxid\t9606\t10090\n")
        self.assertTrue(geo_species.is_mixed(self.meta))
        self.assertFalse(geo_species.is_mixed(None))

    def test_full_axis_and_counts_checked_even_in_excluded_columns(self):
        for value in ("-3", "2.5", "nan", "inf", "", "7X"):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "原始计数"):
                self.matrix.write_text(self.table.replace("\t29\t", f"\t{value}\t"))
                self.prepare()
            self.assertFalse(self.out.exists())
        for bad in ("ENSG00000000103", "ACTB", "ENSMUSG00000000101.2"):
            with self.subTest(gene=bad), self.assertRaises(ValueError):
                self.matrix.write_text(self.table.replace("ENSMUSG00000000103.1", bad))
                self.prepare()
            self.assertFalse(self.out.exists())

    def test_conflicting_metadata_missing_evidence_and_ambiguous_aliases(self):
        for bad in (self.registration.replace("!Sample_taxid_ch1 = 9606", "!Sample_taxid_ch1 = 10090"),
                    self.registration.replace("!Sample_platform_id = GPL89", "!Sample_platform_id = GPL88"),
                    self.registration.replace(self.declaration, "raw counts and normalized FPKM"),
                    self.registration.replace("raw counts", "raw counts and TPM"),
                    self.registration.replace("GSM11", "GSM10"),
                    self.registration.replace("tumor_Rep_2", "tumor_Rep_1")):
            with self.assertRaises(ValueError):
                self.meta.write_text(bad)
                self.prepare()
            self.assertFalse(self.out.exists())


if __name__ == "__main__":
    unittest.main()
