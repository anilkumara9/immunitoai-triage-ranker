"""Tests for the shipped DeepSP axis, SAP_pos_CDR.

Recomputes the headline numbers from the stored CSVs with pure
Python, no scipy, so the test runs with the system Python. Joins
descriptor rows to Jain assays on (heavy, light) exactly as the
benchmark does. Good means HIC under 10 and AC-SINS under 5.
"""
import csv
import math
import os
import unittest

from src.v2.metrics.deepsp import run as deepsp_run

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _ranks(vals):
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    r = [0.0] * len(vals)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def _pearson(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy)


def _spearman(x, y):
    return _pearson(_ranks(x), _ranks(y))


def _auc(scores, labels):
    """AUC of scores vs binary labels, higher score means positive."""
    pos = [s for s, lab in zip(scores, labels) if lab]
    neg = [s for s, lab in zip(scores, labels) if not lab]
    wins = 0.0
    for p in pos:
        for q in neg:
            if p > q:
                wins += 1.0
            elif p == q:
                wins += 0.5
    return wins / (len(pos) * len(neg))


def _load_assays(files):
    merged = {}
    for fname in files:
        with open(os.path.join(ROOT, "data", "raw", fname), newline="") as fh:
            for row in csv.DictReader(fh):
                key = (row["heavy"], row["light"])
                value_col = [k for k in row if k not in ("heavy", "light", "fitness")][0]
                assay = fname.split("_")[-1].split(".")[0]
                merged.setdefault(key, {})[assay] = float(row[value_col])
    return merged


def _load_set(desc_csv, assay_files):
    assays = _load_assays(assay_files)
    rows = []
    with open(os.path.join(ROOT, desc_csv), newline="") as fh:
        for row in csv.DictReader(fh):
            key = (row["Heavy_Chain"], row["Light_Chain"])
            if key not in assays:
                continue
            a = assays[key]
            good = a["HICRT"] < 10 if "HICRT" in a else a["HIC"] < 10
            good = good and a["ACSINS"] < 5
            rows.append((float(row["SAP_pos_CDR"]), a, good))
    return rows


class TestDeepSPModule(unittest.TestCase):
    def test_returns_none_without_descriptor(self):
        result = deepsp_run("EVQLVES", "DIQMTQS", {})
        self.assertIsNone(result.value)
        self.assertEqual(result.name, "sap_pos_cdr")
        self.assertTrue(result.lower_is_better)

    def test_returns_value_with_descriptor(self):
        result = deepsp_run("EVQLVES", "DIQMTQS", {"deepsp_sap_pos_cdr": 30.0})
        self.assertEqual(result.value, 30.0)
        self.assertIn("30.0", result.reason)


class TestDeepSPReplicates(unittest.TestCase):
    def test_sap_pos_cdr_beats_v2_on_both_sets(self):
        for desc_csv, assay_files in [
            ("results/deepsp_jain137.csv", [
                "jain2017biophyscial_HICRT.csv",
                "jain2017biophysical_ACSINS.csv",
            ]),
            ("results/deepsp_jain2024.csv", [
                "jain2024assessment_HIC.csv",
                "jain2024assessment_ACSINS.csv",
            ]),
        ]:
            rows = _load_set(desc_csv, assay_files)
            self.assertGreater(len(rows), 40)
            sap = [r[0] for r in rows]
            hic = [r[1]["HICRT"] if "HICRT" in r[1] else r[1]["HIC"] for r in rows]
            good = [r[2] for r in rows]
            rho = _spearman(sap, hic)
            self.assertGreater(rho, 0.5, f"{desc_csv} HIC rho {rho}")
            oriented_auc = 1.0 - _auc(sap, good)
            self.assertGreater(oriented_auc, 0.70, f"{desc_csv} AUC {oriented_auc}")


if __name__ == "__main__":
    unittest.main()
