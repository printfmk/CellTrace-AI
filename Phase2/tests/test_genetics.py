"""Synthetic controls for the standalone mouse variant analysis."""
import csv
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from genetics import compute

ROOT = Path(__file__).resolve().parents[1]
PARAMS = json.loads((ROOT / "configs/genetics.json").read_text(encoding="utf-8"))


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def simulate(n=150):
    return [[f"{i % 5 + 1}:{i + 100}:C:T", "0", "0", "2"] for i in range(n)]


class GeneticsTests(unittest.TestCase):
    def run_matrix(self, rows, labels=("a", "b", "c"), compressed=False):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        root = Path(folder.name)
        path = root / ("anon.csv.gz" if compressed else "anon.tsv")
        with (gzip.open if compressed else open)(path, "wt", newline="", encoding="utf8") as f:
            writer = csv.writer(f, delimiter="," if compressed else "\t")
            writer.writerow(["variant", *labels])
            writer.writerows(rows)
        out = root / "output"
        summary = compute(path, out, PARAMS)
        self.assertEqual(summary, json.loads((out / "summary.json").read_text("utf8")))
        self.assertEqual(summary["identity"], "unknown")
        return summary, read(out / "pairs.tsv"), out

    def test_synthetic_difference_and_agreement(self):
        result, pairs, _ = self.run_matrix(simulate(), compressed=True)
        self.assertEqual((result["close"], result["divergent"], result["abstained"]), (1, 2, 0))
        self.assertEqual([float(row["distance"]) for row in pairs], [0.0, 1.0, 1.0])
        self.assertEqual(pairs[1]["opposite_homozygotes"], "150")

    def test_rename_reorder_and_change(self):
        baseline = simulate()
        baseline[0][3] = "1"
        _, pairs, _ = self.run_matrix(baseline)
        _, permuted, _ = self.run_matrix([[v, c, a, b] for v, a, b, c in reversed(baseline)],
                                           labels=["r9", "d8", "s5"])
        for key in ("shared", "distance", "concordance", "status", "max_delta"):
            self.assertEqual(pairs[1][key], permuted[0][key])
        _, changed, _ = self.run_matrix([[v, a, a, a] for v, a, b, c in baseline])
        self.assertEqual(float(changed[1]["distance"]), 0.0)
        self.assertEqual(changed[1]["status"], "abstain")
        self.assertIn("队列可变", changed[1]["reason"])

    def test_missing_never_converted_to_reference(self):
        rows = simulate()
        for row in rows[5:]:
            row[2] = "."
        _, pairs, _ = self.run_matrix(rows)
        self.assertEqual(pairs[0]["shared"], "5")
        self.assertIn("共同有效位点不足", pairs[0]["reason"])
        self.assertEqual(pairs[0]["status"], "abstain")
        result, pairs, out = self.run_matrix([["1:15:A:G", "NA", ".", ""]])
        self.assertEqual(result["callable"], 0)
        self.assertEqual(pairs[1]["distance"], "")
        self.assertEqual(read(out / "distance.tsv")[1]["b"], "")

    def test_allelic_depth_and_ambiguity(self):
        rows = [["1:1", "10:0", "0:15", "1:1"], ["2:5", "0:0", "12:3", "8:8"],
                ["3:6", "9:1", "15:5", "7:3"], ["X:10", "8:8", "8:8", "8:8"]]
        result, pairs, out = self.run_matrix(rows)
        self.assertEqual(result["excluded_non_autosomal"], 1)
        self.assertEqual(pairs[0]["shared"], "1")
        self.assertEqual(pairs[0]["strict_shared"], "0")
        self.assertEqual(pairs[0]["mean_depth_a"], "10.0")
        self.assertEqual([row["a"] for row in read(out / "observations.tsv")], ["0", ".", "0"])
        self.assertEqual([row["b"] for row in read(out / "observations.tsv")], ["2", ".", "."])
        self.assertEqual([row["c"] for row in read(out / "observations.tsv")], [".", "1", "1"])

    def test_too_few_sites_and_single_chromosome(self):
        result, _, _ = self.run_matrix(simulate(99))
        self.assertEqual(result["abstained"], 3)
        _, pairs, _ = self.run_matrix([[f"1:{i}", "0", "2", "2"] for i in range(1, 161)])
        self.assertIn("常染色体覆盖不足", pairs[0]["reason"])
        self.assertEqual(pairs[0]["status"], "abstain")

    def test_reads_sensitive_to_depth(self):
        rows = [[v, "16:0", "16:0" if i < 75 else "0:10", "0:16"]
                for i, (v, a, b, c) in enumerate(simulate())]
        _, pairs, _ = self.run_matrix(rows)
        self.assertEqual(pairs[0]["status"], "abstain")
        self.assertEqual(float(pairs[0]["max_delta"]), 0.5)
        self.assertIn("波动过大", pairs[0]["reason"])

    def test_duplicate_and_invalid_values(self):
        for rows in ([["1:2:A:C", "0", "1", "2"], ["chr1:2:A:T", "0", "1", "2"]],
                     [["1:3", "3", "1", "2"]], [["1:3", "0", "9:10", "2"]],
                     [["1:3", "-1:9", "0:0", "12:8"]], [["1:3:G:G", "0", "1", "2"]]):
            with self.subTest(rows=rows):
                with self.assertRaises(ValueError):
                    self.run_matrix(rows)
        with self.assertRaises(ValueError):
            self.run_matrix(simulate(), labels=["a", "a", "b"])


if __name__ == "__main__":
    unittest.main()
