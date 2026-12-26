"""Black-box checks for the two research scripts on invented records."""

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class PortfolioExamples(unittest.TestCase):
    def test_source_qc_flags_known_synthetic_errors(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            subprocess.run(
                [sys.executable, str(ROOT / "scripts/audit_master_table_source_errors.py"),
                 "--input", str(ROOT / "example_data/synthetic_annotations.tsv"),
                 "--output-dir", str(output)],
                check=True, capture_output=True, text=True,
            )
            findings = rows(output / "MASTER_TABLE_SOURCE_QC_ISSUES.tsv")
            self.assertEqual(len(findings), 6)
            types = {row["issue_type"] for row in findings}
            self.assertIn("MISSING_GENE_SYMBOL", types)
            self.assertIn("GENE_START_AFTER_STOP", types)
            self.assertIn("CONTIG_GENE_SYMBOL_CASE_VARIANT", types)
            summary = (output / "MASTER_TABLE_SOURCE_QC_SUMMARY.txt").read_text()
            self.assertIn("Rows checked: 3", summary)
            self.assertIn("SHA256:", summary)

    def test_pattern_membership_matches_independent_summary(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory)
            subprocess.run(
                [sys.executable, str(ROOT / "scripts/01_build_pattern_membership.py"),
                 "--input", str(ROOT / "example_data/synthetic_candidates.tsv"),
                 "--summary", str(ROOT / "example_data/synthetic_pattern_summary.tsv"),
                 "--output-dir", str(output)],
                check=True, capture_output=True, text=True,
            )
            membership = rows(output / "pattern_membership.tsv")
            validation = rows(output / "pattern_membership_validation.tsv")
            self.assertEqual(len(membership), 3)
            self.assertEqual(len(validation), 2)
            self.assertTrue(all(row["status"] == "MATCH" for row in validation))
            self.assertEqual(membership[0]["representative_case"], "DEMO_01|A")


if __name__ == "__main__":
    unittest.main()
