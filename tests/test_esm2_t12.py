"""ESM-2 t12 results: files exist, row counts are right, and the analysis
JSON matches the stored CSVs. Recomputes AUC, good counts, and top 10
percent from the CSVs instead of trusting the JSON. No em dashes.
"""
import csv
import json
import math
import unittest
from pathlib import Path

from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"


def auc(scores, labels):
    pos = [s for s, y in zip(scores, labels) if y == 1]
    neg = [s for s, y in zip(scores, labels) if y == 0]
    wins = 0.0
    for p in pos:
        for n in neg:
            wins += 1.0 if p > n else (0.5 if p == n else 0.0)
    return wins / (len(pos) * len(neg))


def load(name):
    with open(RESULTS / name) as handle:
        return list(csv.DictReader(handle))


class TestEsm2T12(unittest.TestCase):
    def test_files_exist(self):
        for name in ("esm2_t12_jain137.csv", "esm2_t12_jain2024.csv",
                     "esm2_t12_analysis.json"):
            self.assertTrue((RESULTS / name).exists(), name)

    def test_row_counts_and_columns(self):
        rows137 = load("esm2_t12_jain137.csv")
        rows24 = load("esm2_t12_jain2024.csv")
        self.assertEqual(len(rows137), 137)
        self.assertEqual(len(rows24), 43)
        for rows in (rows137, rows24):
            for row in rows:
                for col in ("heavy", "light", "pll_mean", "HIC", "ACSINS"):
                    self.assertIn(col, row)
                self.assertTrue(math.isfinite(float(row["pll_mean"])))

    def test_analysis_matches_csvs(self):
        with open(RESULTS / "esm2_t12_analysis.json") as handle:
            analysis = json.load(handle)
        cases = (
            ("jain137", "esm2_t12_jain137.csv", 54, 7),
            ("jain2024", "esm2_t12_jain2024.csv", 10, 0),
        )
        for key, fname, want_good, want_top_good in cases:
            rows = load(fname)
            pll = [float(r["pll_mean"]) for r in rows]
            good = [1 if (float(r["HIC"]) < 10 and float(r["ACSINS"]) < 5) else 0
                    for r in rows]
            self.assertEqual(sum(good), want_good, key)
            self.assertEqual(analysis[key]["good"], want_good, key)
            self.assertAlmostEqual(analysis[key]["auc_pll_vs_good"],
                                   round(auc(pll, good), 3), places=3, msg=key)
            order = sorted(range(len(rows)), key=lambda i: -pll[i])
            top_n = max(1, round(len(rows) * 0.10))
            top_good = sum(good[i] for i in order[:top_n])
            self.assertEqual(top_good, want_top_good, key)
            self.assertEqual(analysis[key]["top10pct"]["good"], want_top_good, key)
            rho, _ = spearmanr(pll, [float(r["HIC"]) for r in rows])
            self.assertAlmostEqual(analysis[key]["assays"]["HIC"]["rho"],
                                   round(float(rho), 3), places=3, msg=key)

    def test_t12_does_not_ship(self):
        with open(RESULTS / "esm2_t12_analysis.json") as handle:
            analysis = json.load(handle)
        # Ship rule: beat v2 AUC 0.522 on BOTH sets. Jain 2024 is below it.
        self.assertGreater(analysis["jain137"]["auc_pll_vs_good"], 0.522)
        self.assertLess(analysis["jain2024"]["auc_pll_vs_good"], 0.522)

    def test_t6_files_untouched(self):
        self.assertEqual(len(load("esm2_jain137.csv")), 137)
        self.assertEqual(len(load("esm2_jain2024.csv")), 43)


if __name__ == "__main__":
    unittest.main()
