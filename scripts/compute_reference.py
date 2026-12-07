"""Compute the real reference distributions used by v2, from Jain 137.

Run: python3 scripts/compute_reference.py
Prints percentiles (p5, median, p95) for every v2 axis, the CDR-H3 miss
rate with the fixed finder, and the variable domain cut error on the
10 KEGG full length examples, where the true cut is the start of the
constant region (ASTKGPS for heavy, RTVAAPSVFIFPP for kappa light,
GQPKAAPSVTLFPP for lambda light). Paste the printed percentiles into
src/v2/reference.py with the run date. The benchmark recomputes them
and fails if they drift.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.metrics import (
    aggregation_windows,
    cdr_h3,
    fv_charge,
    fv_isoelectric_point,
    liabilities,
    mean_hydrophobicity,
    variable_domain,
)

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"


def percentile(values: list[float], pct: float) -> float:
    ordered = sorted(values)
    if not ordered:
        raise ValueError("no values")
    rank = (len(ordered) - 1) * pct / 100.0
    low = int(rank)
    high = min(low + 1, len(ordered) - 1)
    frac = rank - low
    return ordered[low] * (1 - frac) + ordered[high] * frac


def load_jain() -> list[dict]:
    assays = {
        "HIC": "jain2017biophyscial_HICRT.csv",
        "ACSINS": "jain2017biophysical_ACSINS.csv",
        "CSIBLI": "jain2017biophysical_CSIBLI.csv",
        "SAS": "jain2017biophysical_SAS.csv",
        "SGACSINS": "jain2017biophysical_SGACSINS.csv",
    }
    merged: dict[tuple[str, str], dict] = {}
    for assay, fname in assays.items():
        with open(RAW / fname) as handle:
            for row in csv.DictReader(handle):
                key = (row["heavy"], row["light"])
                value_col = [k for k in row if k not in ("heavy", "light", "fitness")][0]
                merged.setdefault(key, {"heavy": row["heavy"], "light": row["light"]})[assay] = float(row[value_col])
    return list(merged.values())


def main() -> int:
    rows = load_jain()
    print(f"Jain antibodies: {len(rows)}")
    hot, kd, charge, pi, h3len, motif, met = [], [], [], [], [], [], []
    misses = []
    for i, row in enumerate(rows):
        vh, vl = row["heavy"], row["light"]
        agg = aggregation_windows(vh)["hot_windows"] + aggregation_windows(vl)["hot_windows"]
        hot.append(agg)
        kd.append(mean_hydrophobicity(vh + vl))
        charge.append(fv_charge(vh, vl))
        pi.append(fv_isoelectric_point(vh, vl))
        h3 = cdr_h3(vh)
        if h3["found"]:
            h3len.append(h3["length"])
        else:
            misses.append(i + 1)
        liab = liabilities(vh, "H") + liabilities(vl, "L")
        motif.append(sum(1 for x in liab if x["type"] != "oxidation"))
        met.append(sum(1 for x in liab if x["type"] == "oxidation"))
    for name, values in (("hot windows (Fv)", hot), ("mean Kyte-Doolittle", kd),
                         ("Fv net charge", charge), ("Fv pI", pi),
                         ("CDR-H3 length (found only)", h3len),
                         ("motif liabilities", motif), ("methionine count", met)):
        print(f"{name}: n={len(values)} p5={percentile(values, 5):.3f} "
              f"median={percentile(values, 50):.3f} p95={percentile(values, 95):.3f}")
    print(f"CDR-H3 missed: {len(misses)}/137 ({100 * len(misses) / 137:.1f} percent), rows {misses}")

    # KEGG full length truncation check. True cut is the constant region start.
    print("\nKEGG full length cut check (new motif cut vs constant region start):")
    pairs: dict[str, dict[str, str]] = {}
    order: list[str] = []
    name, parts = "", []
    for line in open(ROOT / "examples" / "therapeutics.fasta"):
        line = line.strip()
        if line.startswith(">"):
            if name:
                pairs.setdefault(name[:-2], {})[name[-1]] = "".join(parts)
            name, parts = line[1:], []
            order.append(name)
        elif line:
            parts.append(line)
    if name:
        pairs.setdefault(name[:-2], {})[name[-1]] = "".join(parts)
    for base, chains in pairs.items():
        for chain_key, label in (("H", "VH"), ("L", "VL")):
            full = chains[chain_key]
            if chain_key == "H":
                marker = full.find("ASTKGPS")
            else:
                marker = full.find("RTVAAPSVFIFPP")
                if marker < 0:
                    marker = full.find("GQPKAAPSVTLFPP")
                if marker < 0:
                    marker = full.find("GQPKANPTVTLFPP")
            cut, method = variable_domain(full, chain_key)
            print(f"  {base} {label}: full {len(full)}, true end {marker}, "
                  f"new cut {len(cut)} ({method}), error {len(cut) - marker:+d}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
