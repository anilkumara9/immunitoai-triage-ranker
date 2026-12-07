"""Benchmark the ranker on the Jain 2017 clinical antibodies.

Ground truth is measured, not predicted: HIC retention time, AC-SINS,
CSI-BLI, accelerated stability slope and SGAC-SINS, all from Jain et al.
2017, reformatted by the FLAb project. Lower is better for HIC, AC-SINS,
CSI-BLI and SAS. Higher is better for SGAC-SINS.

Good is defined before looking at ranker scores: HIC under 10 minutes and
AC-SINS under 5 nm. That gives 54 good out of 137. Random top 10 percent
would hold about 39 percent good. The ranker is judged on whether its top
10 percent holds more than that, and on Spearman correlation with each assay.

Weights were fixed before this benchmark ran. Nothing here is fitted to
Jain data. A sequence-similarity split is also reported: antibodies are
grouped greedily by VH identity over 90 percent, groups are split in two,
and the correlation is reported per group, so one antibody family cannot
carry the whole result.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from scipy.stats import spearmanr

from src.ranker import score_candidate

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"

ASSAYS = {
    "HIC": ("jain2017biophyscial_HICRT.csv", "lower"),
    "ACSINS": ("jain2017biophysical_ACSINS.csv", "lower"),
    "CSIBLI": ("jain2017biophysical_CSIBLI.csv", "lower"),
    "SAS": ("jain2017biophysical_SAS.csv", "lower"),
    "SGACSINS": ("jain2017biophysical_SGACSINS.csv", "higher"),
}


def load_jain() -> list[dict]:
    merged: dict[tuple[str, str], dict] = {}
    for assay, (fname, _) in ASSAYS.items():
        with open(RAW / fname) as handle:
            for row in csv.DictReader(handle):
                key = (row["heavy"], row["light"])
                value_col = [k for k in row if k not in ("heavy", "light", "fitness")][0]
                merged.setdefault(key, {"heavy": row["heavy"], "light": row["light"]})[assay] = float(row[value_col])
    return list(merged.values())


def vh_identity(a: str, b: str) -> float:
    n = min(len(a), len(b))
    return sum(1 for x, y in zip(a[:n], b[:n]) if x == y) / max(len(a), len(b))


def similarity_groups(rows: list[dict]) -> list[int]:
    """Greedy groups: a row joins the first group whose leader is over 90 percent identical in VH."""
    leaders: list[str] = []
    groups: list[int] = []
    for row in rows:
        placed = None
        for i, leader in enumerate(leaders):
            if vh_identity(row["heavy"], leader) >= 0.90:
                placed = i
                break
        if placed is None:
            leaders.append(row["heavy"])
            placed = len(leaders) - 1
        groups.append(placed)
    return groups


def main() -> int:
    rows = load_jain()
    print(f"Jain antibodies: {len(rows)}")
    scored = []
    for i, row in enumerate(rows):
        result = score_candidate(f"jain-{i + 1:03d}", row["heavy"], row["light"])
        scored.append({**row, **result})
        scored[-1]["good"] = row["HIC"] < 10.0 and row["ACSINS"] < 5.0

    groups = similarity_groups(rows)
    for i, row in enumerate(scored):
        row["group"] = groups[i]
    print(f"similarity groups at 90 percent VH identity: {max(groups) + 1}")

    for assay, (_, direction) in ASSAYS.items():
        rho, p = spearmanr([r["total_score"] for r in scored], [r[assay] for r in scored])
        sign = "negative is good" if direction == "lower" else "positive is good"
        print(f"{assay}: Spearman rho {rho:.3f}, p {p:.4g} ({sign})")

    ranked = sorted(scored, key=lambda r: r["total_score"], reverse=True)
    top_n = max(1, len(ranked) // 10)
    top = ranked[:top_n]
    good_in_top = sum(1 for r in top if r["good"])
    good_total = sum(1 for r in scored if r["good"])
    print(f"good overall: {good_total}/{len(scored)} ({100 * good_total / len(scored):.1f} percent)")
    print(f"top 10 percent (n={top_n}): {good_in_top} good "
          f"({100 * good_in_top / top_n:.1f} percent), random expectation "
          f"{100 * good_total / len(scored):.1f} percent")
    print(f"enrichment: {(good_in_top / top_n) / (good_total / len(scored)):.2f}x over random")

    mean_good = sum(r["total_score"] for r in scored if r["good"]) / good_total
    mean_poor = sum(r["total_score"] for r in scored if not r["good"]) / (len(scored) - good_total)
    print(f"mean score, good: {mean_good:.1f}; mean score, not good: {mean_poor:.1f}")
    verdicts = {v: sum(1 for r in scored if r["verdict"] == v) for v in ("pass", "warn", "reject")}
    print(f"verdicts on Jain 137: {verdicts}")

    half = sorted(set(groups))
    for label, keep in (("group half A", set(half[::2])), ("group half B", set(half[1::2]))):
        sub = [r for r in scored if r["group"] in keep]
        rho, _ = spearmanr([r["total_score"] for r in sub], [r["HIC"] for r in sub])
        print(f"{label}: n={len(sub)}, HIC Spearman rho {rho:.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
