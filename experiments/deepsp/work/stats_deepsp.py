"""Stats: per-descriptor Spearman rho/p vs each assay, AUC vs good.

Inputs: descriptor CSV (Name + 30 descriptors) and the input CSV used for
that run (Name, Heavy_Chain, Light_Chain) so rows join to Jain assays on
(heavy, light). Jain assays are joined exactly as src/v2/benchmark.py
load_assays does. Good = HIC under 10 and AC-SINS under 5.

Orientation rule, fixed before seeing Jain 2024: for each descriptor, the
direction is set on Jain 137 (flip if its raw AUC vs good is under 0.5),
then the same oriented AUC is computed on Jain 2024. A descriptor ships
only if its oriented AUC beats v2 total score AUC 0.522 on BOTH sets.
The 3-descriptor combination is also fixed on Jain 137 only: sum of
z-scores of the top 3 descriptors by |Spearman vs HIC| on Jain 137,
each oriented so higher means lower HIC on Jain 137.

Usage: python stats_deepsp.py <desc137.csv> <input137.csv> <desc2024.csv> <input2024.csv>
Writes JSON to stdout.
"""
import csv
import json
import math
import sys

RAW = "/home/hatch/workspace/immunitoai-triage-ranker/data/raw"
ASSAYS_2017 = {
    "HIC": "jain2017biophyscial_HICRT.csv",
    "ACSINS": "jain2017biophysical_ACSINS.csv",
    "CSIBLI": "jain2017biophysical_CSIBLI.csv",
    "SAS": "jain2017biophysical_SAS.csv",
    "SGACSINS": "jain2017biophysical_SGACSINS.csv",
}
ASSAYS_2024 = {
    "HIC": "jain2024assessment_HIC.csv",
    "ACSINS": "jain2024assessment_ACSINS.csv",
}


def load_assays(files):
    merged = {}
    for assay, fname in files.items():
        with open(f"{RAW}/{fname}", newline="") as fh:
            for row in csv.DictReader(fh):
                key = (row["heavy"], row["light"])
                value_col = [k for k in row if k not in ("heavy", "light", "fitness")][0]
                merged.setdefault(key, {"heavy": row["heavy"], "light": row["light"]})[assay] = float(row[value_col])
    return merged


def ranks(vals):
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


def pearson(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    if sxx == 0 or syy == 0:
        return float("nan")
    return sxy / math.sqrt(sxx * syy)


def spearman(x, y):
    from scipy.stats import spearmanr
    r, p = spearmanr(x, y)
    return float(r), float(p)


def auc(labels, scores):
    from sklearn.metrics import roc_auc_score
    if len(set(labels)) < 2:
        return float("nan")
    return float(roc_auc_score(labels, scores))


def load_desc(desc_csv, input_csv):
    with open(input_csv, newline="") as fh:
        mapping = {r["Name"]: (r["Heavy_Chain"], r["Light_Chain"]) for r in csv.DictReader(fh)}
    rows = []
    with open(desc_csv, newline="") as fh:
        for r in csv.DictReader(fh):
            key = mapping[r["Name"]]
            rows.append((r["Name"], key, {k: float(v) for k, v in r.items() if k != "Name"}))
    return rows


def main():
    desc137, inp137, desc2024, inp2024 = sys.argv[1:5]
    a137 = load_assays(ASSAYS_2017)
    a2024 = load_assays(ASSAYS_2024)
    d137 = load_desc(desc137, inp137)
    d2024 = load_desc(desc2024, inp2024)
    assert len(d137) == 137, len(d137)
    assert len(d2024) == 43, len(d2024)
    assert all(k in a137 for _, k, _ in d137)
    assert all(k in a2024 for _, k, _ in d2024)
    assert not (set(k for _, k, _ in d137) & set(k for _, k, _ in d2024)), "Jain sets must not overlap"
    good137 = [1 if (a137[k]["HIC"] < 10 and a137[k]["ACSINS"] < 5) else 0 for _, k, _ in d137]
    good2024 = [1 if (a2024[k]["HIC"] < 10 and a2024[k]["ACSINS"] < 5) else 0 for _, k, _ in d2024]
    print(f"Jain 137: n={len(d137)} good={sum(good137)}; Jain 2024: n={len(d2024)} good={sum(good2024)}", file=sys.stderr)
    descs = [k for k in d137[0][2]]
    out = {"n137": len(d137), "good137": sum(good137), "n2024": len(d2024), "good2024": sum(good2024),
           "descriptors": {}}
    # Jain 137 first: per-assay Spearman, raw AUC, orientation
    orient = {}
    hic_abs = []
    for name in descs:
        x137 = [row[2][name] for row in d137]
        entry = {"auc137_raw": auc(good137, x137)}
        orient[name] = 1 if entry["auc137_raw"] >= 0.5 else -1
        entry["auc137_oriented"] = entry["auc137_raw"] if orient[name] == 1 else 1 - entry["auc137_raw"]
        for assay in ASSAYS_2017:
            y = [a137[k][assay] for _, k, _ in d137]
            r, p = spearman(x137, y)
            entry[f"rho137_{assay}"] = r
            entry[f"p137_{assay}"] = p
        hic_abs.append((abs(entry["rho137_HIC"]), name))
        out["descriptors"][name] = entry
    # Jain 2024 with Jain-137 orientation
    for name in descs:
        x24 = [row[2][name] for row in d2024]
        raw = auc(good2024, x24)
        entry = out["descriptors"][name]
        entry["auc2024_raw"] = raw
        entry["auc2024_oriented"] = raw if orient[name] == 1 else 1 - raw
        for assay in ASSAYS_2024:
            y = [a2024[k][assay] for _, k, _ in d2024]
            r, p = spearman(x24, y)
            entry[f"rho2024_{assay}"] = r
            entry[f"p2024_{assay}"] = p
    # 3-descriptor z-sum combination, fixed on Jain 137 only
    top3 = [n for _, n in sorted(hic_abs, reverse=True)[:3]]
    out["combo_top3_by_abs_rho_HIC_137"] = top3
    for tag, rows, assays, good, assay_names in (("137", d137, a137, good137, ASSAYS_2017), ("2024", d2024, a2024, good2024, ASSAYS_2024)):
        stats = {}
        for name in top3:
            vals = [row[2][name] for row in rows]
            m = sum(vals) / len(vals)
            sd = math.sqrt(sum((v - m) ** 2 for v in vals) / len(vals)) or 1.0
            stats[name] = (m, sd)
        # orient each so higher means lower HIC on Jain 137: sign = -sign(rho137_HIC)
        combo = []
        for row in rows:
            s = 0.0
            for name in top3:
                m, sd = stats[name]
                sign = -1 if out["descriptors"][name]["rho137_HIC"] >= 0 else 1
                s += sign * (row[2][name] - m) / sd
            combo.append(s)
        out[f"combo_auc{tag}"] = auc(good, combo)
        for assay in assay_names:
            y = [assays[k][assay] for _, k, _ in rows]
            r, p = spearman(combo, y)
            out[f"combo_rho{tag}_{assay}"] = r
            out[f"combo_p{tag}_{assay}"] = p
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
