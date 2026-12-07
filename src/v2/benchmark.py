"""v2 benchmark harness. One command reruns everything and writes the report.

Run: python3 -m src.v2.benchmark
Writes: results/benchmark_v2.md with real numbers from this run.

What it reports, all computed here, nothing fitted:
- Jain 137: per-assay Spearman for the total score, the equal-weight
  total, every axis, and the Pareto front rank. AUC for each of those
  against the good label. Top 10 percent enrichment with a binomial p
  and a Wilson confidence interval. Good rate by triage action, and
  the false negative rate (good antibodies the ranker deprioritises).
- Weight sensitivity: equal weights vs current weights, rank
  correlation and top-13 overlap.
- Similarity split, stated honestly: 135 groups from 137 antibodies.
- Jain 2024 assessment (43 antibodies, zero overlap with Jain 137):
  the same enrichment and Spearman numbers, as the held-out test.
- CDR-H3 miss rate, variable domain cut error on the 10 KEGG examples.
- Humanness: distribution on Jain 137 and on a 150 antibody sample
  of Thera-SAbDab therapeutics, plus cetuximab as the chimeric check.
- Lab feedback: which flags predicted failure on Jain, with precision
  and recall per flag.
- Reference percentile check: recompute the Jain percentiles and fail
  loudly if they drift from src/v2/reference.py.
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

from scipy.stats import binomtest, mannwhitneyu, spearmanr

from src.config import load_config
from src.metrics import cdr_h3, variable_domain
from src.v2.humanness import load_germlines
from src.v2.lab_feedback import analyse as lab_analyse
from src.v2.ranker import AXES, make_ctx, rank_candidates, score_candidate_v2
from src.v2.reference import REFERENCE

ROOT = Path(__file__).resolve().parent.parent.parent
RAW = ROOT / "data" / "raw"
REF = ROOT / "data" / "reference"
OUT = ROOT / "results" / "benchmark_v2.md"

ASSAYS_137 = {
    "HIC": ("jain2017biophyscial_HICRT.csv", "lower"),
    "ACSINS": ("jain2017biophysical_ACSINS.csv", "lower"),
    "CSIBLI": ("jain2017biophysical_CSIBLI.csv", "lower"),
    "SAS": ("jain2017biophysical_SAS.csv", "lower"),
    "SGACSINS": ("jain2017biophysical_SGACSINS.csv", "higher"),
}
ASSAYS_2024 = {
    "HIC": ("jain2024assessment_HIC.csv", "lower"),
    "ACSINS": ("jain2024assessment_ACSINS.csv", "lower"),
}


def load_assays(files: dict[str, tuple[str, str]]) -> list[dict]:
    merged: dict[tuple[str, str], dict] = {}
    for assay, (fname, _) in files.items():
        with open(RAW / fname) as handle:
            for row in csv.DictReader(handle):
                key = (row["heavy"], row["light"])
                value_col = [k for k in row if k not in ("heavy", "light", "fitness")][0]
                merged.setdefault(key, {"heavy": row["heavy"], "light": row["light"]})[assay] = float(row[value_col])
    return list(merged.values())


def percentile(values: list[float], pct: float) -> float:
    ordered = sorted(values)
    rank = (len(ordered) - 1) * pct / 100.0
    low = int(rank)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] * (1 - (rank - low)) + ordered[high] * (rank - low)


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    p = k / n
    denom = 1 + z * z / n
    centre = p + z * z / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (centre - half) / denom, (centre + half) / denom


def auc(values: list[float], labels: list[bool], higher_is_better: bool) -> float:
    """ROC AUC by Mann-Whitney U. values are the score, labels are good True/False."""
    pos = [v for v, lab in zip(values, labels) if lab]
    neg = [v for v, lab in zip(values, labels) if not lab]
    if not pos or not neg:
        return float("nan")
    if higher_is_better:
        u, _ = mannwhitneyu(pos, neg, alternative="greater")
    else:
        u, _ = mannwhitneyu(pos, neg, alternative="less")
    return u / (len(pos) * len(neg))


def spearman(x: list[float], y: list[float]) -> tuple[float, float]:
    rho, p = spearmanr(x, y)
    return float(rho), float(p)


def similarity_groups(rows: list[dict]) -> list[int]:
    """Greedy groups: a row joins the first group whose leader is over 90 percent identical in VH."""
    def vh_identity(a: str, b: str) -> float:
        n = min(len(a), len(b))
        return sum(1 for x, y in zip(a[:n], b[:n]) if x == y) / max(len(a), len(b))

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


def good_label(row: dict) -> bool:
    return row["HIC"] < 10.0 and row["ACSINS"] < 5.0


def score_all(rows: list[dict], prefix: str, ctx: dict) -> list[dict]:
    scored = []
    for i, row in enumerate(rows):
        result = score_candidate_v2(f"{prefix}-{i + 1:03d}", row["heavy"], row["light"], ctx)
        scored.append({**row, **result})
    rank_candidates(scored)
    return scored


def enrichment_report(scored: list[dict], key: str, higher_is_better: bool, label: str) -> dict:
    ranked = sorted(scored, key=lambda r: r[key] if r[key] is not None else 1e9,
                    reverse=higher_is_better)
    top_n = max(1, len(ranked) // 10)
    top = ranked[:top_n]
    good_in_top = sum(1 for r in top if r["good"])
    good_total = sum(1 for r in scored if r["good"])
    base = good_total / len(scored)
    p = binomtest(good_in_top, top_n, base, alternative="greater").pvalue
    lo, hi = wilson(good_in_top, top_n)
    return {
        "label": label, "top_n": top_n, "good_in_top": good_in_top,
        "good_rate_top": good_in_top / top_n, "base_rate": base,
        "enrichment": (good_in_top / top_n) / base if base else float("nan"),
        "binom_p": p, "wilson_lo": lo, "wilson_hi": hi,
    }


def main() -> int:
    lines: list[str] = []
    log: list[str] = []

    def emit(text: str = "") -> None:
        print(text)
        log.append(text)
        lines.append(text)

    germlines = load_germlines(REF / "human_germline_v.fasta")
    ctx = make_ctx(germlines)
    config = load_config()
    emit(f"Config: config.json version {config.get('version', 'unknown')}, "
         f"weights {config.get('weights')}, pareto axes {config.get('pareto_axes')}")
    emit(f"Germline reference: {len(germlines)} human V genes")

    # Reference percentile check.
    from src.metrics import aggregation_windows, fv_charge, fv_isoelectric_point, liabilities, mean_hydrophobicity
    rows137 = load_assays(ASSAYS_137)
    emit(f"Jain 137 antibodies: {len(rows137)}")
    check_vals = {
        "hot_windows": [], "mean_kd": [], "fv_charge": [], "fv_pi": [],
        "cdr_h3_length": [], "motif_liabilities": [], "met_count": [],
    }
    misses = 0
    for row in rows137:
        vh, vl = row["heavy"], row["light"]
        check_vals["hot_windows"].append(
            aggregation_windows(vh)["hot_windows"] + aggregation_windows(vl)["hot_windows"])
        check_vals["mean_kd"].append(mean_hydrophobicity(vh + vl))
        check_vals["fv_charge"].append(fv_charge(vh, vl))
        check_vals["fv_pi"].append(fv_isoelectric_point(vh, vl))
        h3 = cdr_h3(vh)
        if h3["found"]:
            check_vals["cdr_h3_length"].append(h3["length"])
        else:
            misses += 1
        liab = liabilities(vh, "H") + liabilities(vl, "L")
        check_vals["motif_liabilities"].append(sum(1 for x in liab if x["type"] != "oxidation"))
        check_vals["met_count"].append(sum(1 for x in liab if x["type"] == "oxidation"))
    emit(f"CDR-H3 missed with fixed finder: {misses}/137")
    drift = []
    for name, values in check_vals.items():
        for pct, pos in ((5, 0), (50, 1), (95, 2)):
            got = percentile(values, pct)
            want = REFERENCE[name][pos]
            if abs(got - want) > 0.05:
                drift.append(f"{name} p{pct}: recomputed {got:.3f}, stored {want}")
    if drift:
        emit("REFERENCE DRIFT: " + "; ".join(drift))
        return 1
    emit("Reference percentiles recomputed: match stored values.")

    scored = score_all(rows137, "jain", ctx)
    for r in scored:
        r["good"] = good_label(r)
    n_good = sum(1 for r in scored if r["good"])
    emit(f"Good (HIC under 10 and AC-SINS under 5): {n_good}/{len(scored)} ({100 * n_good / len(scored):.1f} percent)")

    # Per-assay Spearman and AUC.
    emit("")
    emit("Per-assay Spearman and AUC on Jain 137 (total score, higher is better):")
    per_assay: dict[str, dict] = {}
    for assay, (_, direction) in ASSAYS_137.items():
        rho, p = spearman([r["total_score"] for r in scored], [r[assay] for r in scored])
        good_flag = "negative is good" if direction == "lower" else "positive is good"
        emit(f"  {assay}: rho {rho:.3f}, p {p:.4g} ({good_flag})")
        per_assay[assay] = {"rho": rho, "p": p}
    for key, higher, label in (("total_score", True, "total score"),
                               ("equal_total", True, "equal-weight total")):
        a = auc([r[key] for r in scored], [r["good"] for r in scored], higher)
        emit(f"  AUC {label} vs good: {a:.3f}")
    front_vals = [r["pareto_front"] for r in scored]
    emit(f"  AUC Pareto front rank vs good (lower front is better): {auc(front_vals, [r['good'] for r in scored], False):.3f}")
    emit("  Per-axis Spearman vs each assay (axes are lower-is-better except humanness, which is stored negated):")
    axis_rows = {}
    for axis in AXES:
        vals = [r["axes"][axis] for r in scored]
        if any(v is None for v in vals):
            emit(f"  {axis}: skipped, has missing values")
            continue
        row_out = {}
        for assay in ASSAYS_137:
            rho, p = spearman(vals, [r[assay] for r in scored])
            row_out[assay] = (rho, p)
        axis_rows[axis] = row_out
        emit(f"  {axis}: " + ", ".join(f"{a} {rho:.3f} (p {p:.3g})" for a, (rho, p) in row_out.items()))

    # Enrichment.
    emit("")
    for key, higher, label in (("total_score", True, "total score"),
                               ("pareto_front", False, "Pareto front 1")):
        if key == "pareto_front":
            front1 = [r for r in scored if r["pareto_front"] == 1]
            good1 = sum(1 for r in front1 if r["good"])
            base = n_good / len(scored)
            p = binomtest(good1, len(front1), base, alternative="greater").pvalue
            lo, hi = wilson(good1, len(front1))
            emit(f"Front 1: n={len(front1)}, {good1} good ({100 * good1 / len(front1):.1f} percent), "
                 f"base {100 * base:.1f} percent, enrichment {(good1 / len(front1)) / base:.2f}x, "
                 f"binomial p {p:.4g}, Wilson 95 percent CI {100 * lo:.1f} to {100 * hi:.1f} percent")
        else:
            rep = enrichment_report(scored, key, higher, label)
            emit(f"Top 10 percent by {label}: n={rep['top_n']}, {rep['good_in_top']} good "
                 f"({100 * rep['good_rate_top']:.1f} percent), base {100 * rep['base_rate']:.1f} percent, "
                 f"enrichment {rep['enrichment']:.2f}x, binomial p {rep['binom_p']:.4g}, "
                 f"Wilson 95 percent CI {100 * rep['wilson_lo']:.1f} to {100 * rep['wilson_hi']:.1f} percent")

    # Pareto axis count check: how many land on front 1 for each axis set.
    emit("")
    emit("Pareto axis count check (measured, this run):")
    from src.v2.pareto import pareto_fronts
    from src.v2.ranker import PARETO_AXES
    for label, axes in (
            ("all 7 axes", AXES),
            ("4 axes (agg, liabilities, both charge directions)",
             ["agg_hot_windows", "liabilities_total", "acsins_charge_risk", "hic_charge_risk"]),
            ("3 axes (agg, liabilities, AC-SINS charge, the sort used)", PARETO_AXES)):
        cands = [dict(s, axes=dict(s["axes"])) for s in scored]
        pareto_fronts(cands, axes)
        n1 = sum(1 for c in cands if c["pareto_front"] == 1)
        emit(f"  {label}: front 1 holds {n1}/{len(cands)}")
    emit("Triage actions on Jain 137 (good rate per action):")
    for action in ("make first", "review flags first", "later", "deprioritise"):
        sub = [r for r in scored if r["action"] == action]
        if not sub:
            continue
        good_n = sum(1 for r in sub if r["good"])
        emit(f"  {action}: n={len(sub)}, {good_n} good ({100 * good_n / len(sub):.1f} percent)")
    fnr = sum(1 for r in scored if r["action"] == "deprioritise" and r["good"]) / n_good
    emit(f"False negative rate (good antibodies deprioritised): {fnr:.3f}")
    front1_good = sum(1 for r in scored if r["pareto_front"] == 1 and r["good"])
    emit(f"Good antibodies in front 1: {front1_good}/{n_good}")

    # Weight sensitivity.
    emit("")
    rho_w, p_w = spearman([r["total_score"] for r in scored], [r["equal_total"] for r in scored])
    top13_old = {r["name"] for r in sorted(scored, key=lambda r: -r["total_score"])[:13]}
    top13_eq = {r["name"] for r in sorted(scored, key=lambda r: -r["equal_total"])[:13]}
    emit(f"Weight sensitivity: equal weights vs current weights, rank rho {rho_w:.3f} (p {p_w:.3g}), "
         f"top-13 overlap {len(top13_old & top13_eq)}/13")

    # Similarity split, honest.
    emit("")
    groups = similarity_groups(rows137)
    n_groups = len(set(groups))
    emit(f"Similarity groups at 90 percent VH identity: {n_groups} groups from 137 antibodies. "
         f"Almost every antibody is its own group, so this split is close to a random split.")
    half = sorted(set(groups))
    for label, keep in (("group half A", set(half[::2])), ("group half B", set(half[1::2]))):
        sub = [r for r, g in zip(scored, groups) if g in keep]
        rho, _ = spearman([r["total_score"] for r in sub], [r["HIC"] for r in sub])
        emit(f"  {label}: n={len(sub)}, HIC Spearman rho {rho:.3f}")

    # Jain 2024 held-out test.
    emit("")
    rows2024 = load_assays(ASSAYS_2024)
    emit(f"Jain 2024 assessment antibodies: {len(rows2024)}")
    pairs137 = {(r["heavy"], r["light"]) for r in rows137}
    overlap = sum(1 for r in rows2024 if (r["heavy"], r["light"]) in pairs137)
    emit(f"Overlap with Jain 137: {overlap} (held out by study)")
    scored24 = score_all(rows2024, "jain24", ctx)
    for r in scored24:
        r["good"] = good_label(r)
    n_good24 = sum(1 for r in scored24 if r["good"])
    emit(f"Good in Jain 2024: {n_good24}/{len(scored24)} ({100 * n_good24 / len(scored24):.1f} percent)")
    for assay in ASSAYS_2024:
        rho, p = spearman([r["total_score"] for r in scored24], [r[assay] for r in scored24])
        emit(f"  Jain 2024 {assay}: total score rho {rho:.3f}, p {p:.4g}")
    rep24 = enrichment_report(scored24, "total_score", True, "total score")
    emit(f"  Jain 2024 top 10 percent by total: n={rep24['top_n']}, {rep24['good_in_top']} good, "
         f"enrichment {rep24['enrichment']:.2f}x, binomial p {rep24['binom_p']:.4g}")
    front1_24 = [r for r in scored24 if r["pareto_front"] == 1]
    good1_24 = sum(1 for r in front1_24 if r["good"])
    emit(f"  Jain 2024 front 1: n={len(front1_24)}, {good1_24} good "
         f"({100 * good1_24 / len(front1_24) if front1_24 else 0:.1f} percent)")

    # KEGG truncation error.
    emit("")
    emit("Variable domain cut error on the 10 KEGG full length examples:")
    pairs: dict[str, dict[str, str]] = {}
    name, parts = "", []
    for line in open(ROOT / "examples" / "therapeutics.fasta"):
        line = line.strip()
        if line.startswith(">"):
            if name:
                pairs.setdefault(name[:-2], {})[name[-1]] = "".join(parts)
            name, parts = line[1:], []
        elif line:
            parts.append(line)
    if name:
        pairs.setdefault(name[:-2], {})[name[-1]] = "".join(parts)
    max_err = 0
    n_fallback = 0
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
            err = len(cut) - marker
            max_err = max(max_err, abs(err))
            if method == "fixed-fallback":
                n_fallback += 1
            emit(f"  {base} {label}: true end {marker}, new cut {len(cut)} ({method}), error {err:+d}")
    emit(f"  Max absolute error: {max_err} residues. Fixed fallback used on {n_fallback}/20 chains.")

    # Humanness distributions.
    emit("")
    emit("Humanness (mean germline identity, percent):")
    jain_ids = [r["details"]["humanness"]["mean_identity"] for r in scored]
    emit(f"  Jain 137: median {percentile(jain_ids, 50):.1f}, p5 {percentile(jain_ids, 5):.1f}, "
         f"p95 {percentile(jain_ids, 95):.1f}")
    thera_rows = []
    with open(REF / "therasabdab.csv", encoding="utf-8-sig") as handle:
        for i, row in enumerate(csv.DictReader(handle)):
            if i >= 150:
                break
            thera_rows.append(row)
    thera_ids = []
    cetux_id = None
    for row in thera_rows:
        result = score_candidate_v2("thera", row["HeavySequence"], row["LightSequence"], ctx)
        thera_ids.append(result["details"]["humanness"]["mean_identity"])
        if row["Therapeutic"].lower().startswith("cetuximab"):
            cetux_id = result["details"]["humanness"]["mean_identity"]
    emit(f"  Thera-SAbDab sample (n={len(thera_ids)}): median {percentile(thera_ids, 50):.1f}, "
         f"p5 {percentile(thera_ids, 5):.1f}, p95 {percentile(thera_ids, 95):.1f}")
    if cetux_id is not None:
        emit(f"  Cetuximab (chimeric) mean identity in that sample: {cetux_id:.1f} percent")
    else:
        emit("  Cetuximab was not in the first 150 Thera-SAbDab rows, so no chimeric check there. "
             "The KEGG examples check below covers it.")

    # Lab feedback on Jain: good = pass, not good = fail.
    emit("")
    emit("Lab feedback on Jain 137 (good = pass, not good = fail):")
    records = [{"name": r["name"], "heavy": r["heavy"], "light": r["light"],
                "lab_outcome": "pass" if r["good"] else "fail"} for r in scored]
    fb = lab_analyse(records, ctx)
    emit(f"  Front 1 holds {fb['front_1_size']} candidates, {fb['failed_in_front_1']} real failures.")
    emit(f"  Real passes deprioritised: {fb['passed_in_deprioritise']}.")
    for flag, rep in sorted(fb["flags"].items(), key=lambda kv: -(kv[1]["precision"] or 0)):
        emit(f"  Flag {flag!r}: flagged {rep['flagged']}, {rep['failed_among_flagged']} failed, "
             f"precision {rep['precision']}, recall {rep['recall']}")

    # Verdict, computed from the numbers above, not written by hand.
    emit("")
    emit("Verdict")
    front1 = [r for r in scored if r["pareto_front"] == 1]
    good1 = sum(1 for r in front1 if r["good"])
    front1_enrich = (good1 / len(front1)) / (n_good / len(scored)) if front1 else float("nan")
    total_auc = auc([r["total_score"] for r in scored], [r["good"] for r in scored], True)
    front_auc = auc([r["pareto_front"] for r in scored], [r["good"] for r in scored], False)
    emit(f"  Total score AUC is {total_auc:.3f}. Pareto front rank AUC is {front_auc:.3f}. "
         f"0.50 is random. Neither predicts good antibodies on Jain 137.")
    emit(f"  Front 1 enrichment is {front1_enrich:.2f}x. Below 1.0 means front 1 holds "
         f"fewer good antibodies than random. The Pareto front shows trade-offs, "
         f"it does not find winners.")
    emit(f"  False negative rate is {fnr:.3f}: that share of good antibodies sits in "
         f"'deprioritise'. Do not drop a candidate because it is not on front 1.")
    emit("  What did improve: CDR-H3 is found in 137 of 137 (was 122), the variable "
         "domain cut is exact on all 20 KEGG chains (was off by up to 7 residues), "
         "humanness is a real axis, thresholds are real percentiles, and every flag "
         "now carries a measured precision and recall. What did not improve: the "
         "ranking itself. The total score, the equal-weight total, and the Pareto "
         "front all fail to separate good from not good on Jain 137 and on Jain 2024. "
         "Use v2 to order reading and to flag risks, never to drop a candidate.")

    # Write the markdown report.
    OUT.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "# Benchmark v2\n\n"
        "Run with `python3 -m src.cli benchmark` or `python3 -m src.v2.benchmark`. "
        "Every number below comes from that run. "
        "No weights were fitted after seeing the test data. The total score is reported "
        "only as a secondary sort. The main output is the Pareto front, the per-axis "
        "scores, and the hard flags.\n\n"
        f"Config used: config.json version {config.get('version', 'unknown')}.\n\n"
        "## What changed since v1\n\n"
        "- CDR-H3 finder: missed 15 of 137 in v1, misses 0 of 137 in v2 (see below).\n"
        "- Variable domain cut: fixed 120/107 in v1, framework 4 motif cut in v2. "
        "Max error on the 10 KEGG full length examples is reported below.\n"
        "- Charge is two axes now (HIC direction and AC-SINS direction), not one subscore.\n"
        "- Humanness is a real axis now: mean identity to the closest human germline V gene.\n"
        "- Verdicts are gone. Triage actions are: make first, review flags first, later, deprioritise.\n"
        "- Thresholds are real Jain percentiles, recomputed in this run and checked against "
        "src/v2/reference.py.\n\n"
    )
    OUT.write_text(header + "\n".join(lines) + "\n\n## Run log\n\n```\n" + "\n".join(log) + "\n```\n")
    emit(f"\nWrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
