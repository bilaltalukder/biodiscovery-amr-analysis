import csv
import io
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts.validate_primary_dataset import parse_core_genes_json, validate_csv


class ParseCoreGenesTests(unittest.TestCase):
    def test_parses_gene_and_method(self):
        calls, errors = parse_core_genes_json('["blaTEM-1=COMPLETE", "gyrA_S83I=POINT"]')
        self.assertEqual(calls, [("blaTEM-1", "COMPLETE"), ("gyrA_S83I", "POINT")])
        self.assertEqual(errors, [])

    def test_reports_invalid_json_and_non_array(self):
        self.assertTrue(parse_core_genes_json("not-json")[1][0].startswith("invalid JSON:"))
        self.assertIn("expected a JSON array", parse_core_genes_json('{"x": 1}')[1][0])

    def test_reports_malformed_entries_and_keeps_valid_call(self):
        calls, errors = parse_core_genes_json('["gene=COMPLETE", "missing-separator", 7, "=POINT"]')
        self.assertEqual(calls, [("gene", "COMPLETE")])
        self.assertEqual(len(errors), 3)


class ValidateCsvTests(unittest.TestCase):
    def validate_text(self, rows, expected_rows):
        from scripts.validate_primary_dataset import EXPECTED_COLUMNS

        stream = io.StringIO(newline="")
        writer = csv.writer(stream)
        writer.writerow(EXPECTED_COLUMNS)
        writer.writerows(rows)
        content = stream.getvalue()
        with patch.object(Path, "open", return_value=io.StringIO(content)):
            return validate_csv(Path("fixture.csv"), expected_rows=expected_rows)

    def test_counts_duplicates_clusters_and_methods(self):
        rows = [
            ["t", "BS1", "ASM1", "C1", "", "", "", "", "2", "1", "v", "db", "COMBINED", '["geneA=COMPLETE"]'],
            ["t", "BS1", "ASM2", "C1", "", "", "", "", "2", "2", "v", "db", "COMBINED", '["geneA=POINT", "geneB=HMM"]'],
            ["t", "BS2", "ASM3", "", "", "", "", "", "0", "0", "v", "db", "COMBINED", "[]"],
        ]
        report = self.validate_text(rows, expected_rows=3)

        checks = report["checks"]
        self.assertEqual(report["status"], "passed")
        self.assertEqual(checks["biosample_ids"]["duplicate_id_count"], 1)
        self.assertEqual(checks["biosample_ids"]["duplicate_extra_rows"], 1)
        self.assertEqual(checks["cluster_assignment"]["unique_genomic_clusters"], 1)
        self.assertEqual(checks["cluster_assignment"]["unclustered_records"], 1)
        self.assertEqual(checks["detection_methods"]["call_counts"]["COMPLETE"], 1)
        self.assertEqual(checks["detection_methods"]["call_counts"]["POINT"], 1)
        self.assertEqual(checks["detection_methods"]["call_counts"]["HMM"], 1)

    def test_flags_malformed_and_count_mismatch(self):
        report = self.validate_text(
            [["t", "BS1", "ASM1", "", "", "", "", "", "1", "2", "v", "db", "COMBINED", '["bad-entry"]']],
            expected_rows=1,
        )
        self.assertEqual(report["status"], "failed")
        self.assertEqual(report["checks"]["core_genes_json"]["malformed_entry_count"], 1)
        self.assertEqual(report["checks"]["core_genes_json"]["core_gene_count_mismatched_rows"], 1)


if __name__ == "__main__":
    unittest.main()
