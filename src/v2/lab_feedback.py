"""Lab feedback module: learn from past designs and their lab outcomes.

Input: a list of records, one per past design. Each record has:
- name, heavy, light: the sequences
- lab_outcome: "pass" or "fail" (measured in the lab, not predicted)
- failure_mode: optional short text, for example "aggregation" or "low expression"

Output: for every hard flag and every axis, how well it predicted
failure. Precision is the share of flagged candidates that really
failed. Recall is the share of real failures the flag caught. A flag
with high precision and low recall is a useful warning, not a screen.
A flag with low precision is noise and should be dropped or retuned.

This module never trains on the outcomes. It only reports which flags
predicted failure, so the next design round can use them honestly.
"""
from __future__ import annotations

from src.v2.ranker import make_ctx, rank_candidates, score_candidate_v2


def analyse(records: list[dict], ctx: dict | None = None) -> dict:
    """Score the records with v2 and report per-flag and per-axis prediction."""
    ctx = ctx or make_ctx()
    scored = []
    for rec in records:
        result = score_candidate_v2(rec["name"], rec["heavy"], rec["light"], ctx)
        result["lab_outcome"] = rec["lab_outcome"]
        result["failure_mode"] = rec.get("failure_mode", "")
        scored.append(result)
    rank_candidates(scored)
    failed = [r for r in scored if r["lab_outcome"] == "fail"]
    passed = [r for r in scored if r["lab_outcome"] == "pass"]
    n_fail = len(failed)

    flag_report: dict[str, dict] = {}
    all_flags = sorted({f for r in scored for f in r["flags"]})
    for flag in all_flags:
        flagged = [r for r in scored if flag in r["flags"]]
        failed_flagged = [r for r in flagged if r["lab_outcome"] == "fail"]
        flag_report[flag] = {
            "flagged": len(flagged),
            "failed_among_flagged": len(failed_flagged),
            "precision": round(len(failed_flagged) / len(flagged), 3) if flagged else None,
            "recall": round(len(failed_flagged) / n_fail, 3) if n_fail else None,
        }

    axis_report: dict[str, dict] = {}
    for axis in ("agg_hot_windows", "mean_kd", "liabilities_total",
                 "acsins_charge_risk", "hic_charge_risk", "cdr_h3_len_risk", "humanness"):
        f_vals = [r["axes"][axis] for r in failed if r["axes"][axis] is not None]
        p_vals = [r["axes"][axis] for r in passed if r["axes"][axis] is not None]
        if f_vals and p_vals:
            axis_report[axis] = {
                "mean_failed": round(sum(f_vals) / len(f_vals), 3),
                "mean_passed": round(sum(p_vals) / len(p_vals), 3),
                "n_failed": len(f_vals),
                "n_passed": len(p_vals),
            }

    front1 = [r for r in scored if r["pareto_front"] == 1]
    return {
        "n": len(scored),
        "n_failed": n_fail,
        "n_passed": len(passed),
        "failed_in_front_1": sum(1 for r in front1 if r["lab_outcome"] == "fail"),
        "front_1_size": len(front1),
        "passed_in_deprioritise": sum(1 for r in scored
                                      if r["action"] == "deprioritise" and r["lab_outcome"] == "pass"),
        "flags": flag_report,
        "axes": axis_report,
    }


def report_text(result: dict) -> str:
    """The analysis as plain text, for a lab meeting."""
    lines = [
        f"Lab feedback on {result['n']} past designs: {result['n_failed']} failed, "
        f"{result['n_passed']} passed.",
        f"Front 1 holds {result['front_1_size']} candidates, "
        f"{result['failed_in_front_1']} of them real failures.",
        f"Real passes the ranker would deprioritise: {result['passed_in_deprioritise']}. "
        f"That is the false negative count. If it is high, the ranker is hiding winners.",
        "",
        "Flags, best first by precision:",
    ]
    flags = sorted(result["flags"].items(), key=lambda kv: -(kv[1]["precision"] or 0))
    for flag, rep in flags:
        lines.append(
            f"  {flag}: flagged {rep['flagged']}, {rep['failed_among_flagged']} failed "
            f"(precision {rep['precision']}, recall {rep['recall']})")
    lines.append("")
    lines.append("Axes, failed mean vs passed mean (lower is better on every axis):")
    for axis, rep in result["axes"].items():
        lines.append(f"  {axis}: failed {rep['mean_failed']}, passed {rep['mean_passed']}")
    return "\n".join(lines)
