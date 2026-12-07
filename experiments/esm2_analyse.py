"""Analyse ESM-2 PLL vs Jain assays. No fitting. Higher PLL is better.

Reads results/<prefix>_jain137.csv and results/<prefix>_jain2024.csv, reports
Spearman rho and p per assay, AUC vs good (HIC under 10 and AC-SINS
under 5), and top-10-percent enrichment with binomial p and Wilson CI.
Prints a JSON summary to stdout and writes results/<prefix>_analysis.json
(or the file given with --out).
"""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from scipy.stats import binomtest, spearmanr


def auc(scores: list[float], labels: list[int]) -> float:
    pos = [s for s, y in zip(scores, labels) if y == 1]
    neg = [s for s, y in zip(scores, labels) if y == 0]
    if not pos or not neg:
        return float("nan")
    wins = 0.0
    for p in pos:
        for n in neg:
            wins += 1.0 if p > n else (0.5 if p == n else 0.0)
    return wins / (len(pos) * len(neg))


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    m = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - m) / d, (c + m) / d


def analyse(path: Path, assays: list[str]) -> dict:
    rows = list(csv.DictReader(open(path)))
    pll = [float(r["pll_mean"]) for r in rows]
    out: dict = {"n": len(rows), "pll_mean_range": [min(pll), max(pll)], "assays": {}}
    for assay in assays:
        vals = [float(r[assay]) for r in rows]
        rho, p = spearmanr(pll, vals)
        out["assays"][assay] = {"rho": round(float(rho), 3), "p": float(p)}
    if "HIC" in assays and "ACSINS" in assays:
        good = [1 if (float(r["HIC"]) < 10 and float(r["ACSINS"]) < 5) else 0 for r in rows]
        out["good"] = sum(good)
        out["auc_pll_vs_good"] = round(auc(pll, good), 3)
        order = sorted(range(len(rows)), key=lambda i: -pll[i])
        top_n = max(1, round(len(rows) * 0.10))
        top_good = sum(good[i] for i in order[:top_n])
        base = sum(good) / len(rows)
        lo, hi = wilson(top_good, top_n)
        out["top10pct"] = {
            "n": top_n,
            "good": top_good,
            "rate": round(top_good / top_n, 3),
            "base_rate": round(base, 3),
            "enrichment": round((top_good / top_n) / base, 2) if base else None,
            "binomial_p": float(binomtest(top_good, top_n, base).pvalue),
            "wilson_ci": [round(lo, 3), round(hi, 3)],
        }
    return out


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", default="esm2")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    summary: dict = {"model_prefix": args.prefix}
    p137 = ROOT / "results" / f"{args.prefix}_jain137.csv"
    if p137.exists():
        summary["jain137"] = analyse(p137, ["HIC", "ACSINS", "CSIBLI", "SAS", "SGACSINS"])
    p24 = ROOT / "results" / f"{args.prefix}_jain2024.csv"
    if p24.exists():
        summary["jain2024"] = analyse(p24, ["HIC", "ACSINS"])
    out_path = Path(args.out) if args.out else ROOT / "results" / f"{args.prefix}_analysis.json"
    with open(out_path, "w") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
