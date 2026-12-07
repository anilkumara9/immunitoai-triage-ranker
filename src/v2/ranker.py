"""v2 ranker: per-axis scores, Pareto fronts, hard flags, triage actions.

Main output per candidate:
- axes: one value per metric, all lower-is-better for the Pareto sort.
- pareto_front: 1 means nobody dominates this candidate.
- flags: hard flags from src/v2/flags.py. A flag never drops a
  candidate, it changes the action to "review flags first".
- action: make first / review flags first / later / deprioritise.
- total_score: the v1 weighted total, kept only as a secondary sort,
  with its limits stated. equal_total: the same total with equal
  weights, for the sensitivity check.

No candidate is rejected on score alone. There is no pass/warn/reject
verdict in v2, because the v1 verdicts were incoherent and the total
score behind them has no predictive signal.
"""
from __future__ import annotations

from src.metrics import variable_domain
from src.ranker import (
    agg_score,
    cdr_score,
    charge_score,
    liability_score,
    solubility_score,
    total_from_subscores,
)
from src.v2.flags import hard_flags
from src.v2.metrics import REGISTRY
from src.v2.pareto import pareto_fronts

AXES = [
    "agg_hot_windows",
    "mean_kd",
    "liabilities_total",
    "acsins_charge_risk",
    "hic_charge_risk",
    "cdr_h3_len_risk",
    "humanness",
]

# Axes used for the Pareto sort. Measured on Jain 137, 3 Dec 2026:
# all 7 axes put 123 of 137 on front 1, which is no ranking at all.
# 4 axes (agg, liabilities, both charge directions) put 104 on front 1.
# These 3 put 13 on front 1, with fronts spread from 1 to 11.
# The other 4 axes are still computed, shown on every row, and used
# for flags. The HIC direction of charge is shown beside the AC-SINS
# direction on every candidate, so the trade-off stays visible even
# though only one charge direction is in the sort. AC-SINS is the
# sort axis because self association is the failure that kills a
# formulation; HIC is the trade-off a human reads next to it.
PARETO_AXES = ["agg_hot_windows", "liabilities_total", "acsins_charge_risk"]


def make_ctx(germlines: list | None = None) -> dict:
    return {"germlines": germlines or []}


def score_candidate_v2(name: str, heavy: str, light: str, ctx: dict | None = None) -> dict:
    """Score one paired heavy and light chain. Light may be empty."""
    ctx = ctx or make_ctx()
    vh, vh_method = variable_domain(heavy, "H")
    vl, vl_method = variable_domain(light, "L") if light else ("", "as-is")
    results = [run(vh, vl, ctx) for run in REGISTRY]
    axes = {r.name: r.value for r in results}
    details = {r.name: r.details for r in results}
    reasons = {r.name: r.reason for r in results}

    # Secondary total, same subscores as v1, for comparison only.
    liab = details["liabilities_total"]
    h3 = details["cdr_h3_len_risk"]
    sub = {
        "aggregation": agg_score(int(axes["agg_hot_windows"]), details["agg_hot_windows"]["max_window"]),
        "solubility": solubility_score(axes["mean_kd"]),
        "liabilities": liability_score(liab["motif_count"], liab["met_count"],
                                       "M" in (h3.get("cdr_h3_seq") or "")),
        "charge": charge_score(details["acsins_charge_risk"]["fv_charge"],
                               details["acsins_charge_risk"]["fv_pi"]),
        "cdr": cdr_score(h3.get("cdr_h3_len") if h3.get("cdr_h3_len") != "" else None),
    }
    total = total_from_subscores(sub)
    present = {k: v for k, v in sub.items() if v is not None}
    equal_total = round(sum(present.values()) / len(present)) if present else 0

    return {
        "name": name,
        "version": "2.0.0",
        "vh_len": len(vh),
        "vl_len": len(vl),
        "vh_method": vh_method,
        "vl_method": vl_method,
        "axes": axes,
        "details": details,
        "reasons": reasons,
        "subscores": sub,
        "total_score": total,
        "equal_total": equal_total,
        "pareto_front": None,
        "dominated_by": None,
        "dominates": None,
        "flags": [],
        "action": "",
    }


def rank_candidates(candidates: list[dict]) -> list[dict]:
    """Add Pareto fronts, flags, and triage actions to scored candidates."""
    pareto_fronts(candidates, PARETO_AXES)
    for cand in candidates:
        cand["flags"] = hard_flags(cand)
        front = cand["pareto_front"]
        if front == 1 and not cand["flags"]:
            cand["action"] = "make first"
        elif front == 1:
            cand["action"] = "review flags first"
        elif front in (2, 3):
            cand["action"] = "later"
        else:
            cand["action"] = "deprioritise"
    return candidates


def triage_reason(cand: dict) -> str:
    """One plain line per candidate: front, flags, and what wins and loses."""
    axes = cand["axes"]
    wins = []
    if axes["hic_charge_risk"] is not None and axes["acsins_charge_risk"] is not None:
        wins.append(f"charge {cand['details']['acsins_charge_risk']['fv_charge']:.1f} "
                    f"(helps HIC, hurts AC-SINS)")
    flags = "; ".join(cand["flags"]) if cand["flags"] else "no hard flags"
    return (f"Front {cand['pareto_front']}, {cand['action']}. {flags}. "
            f"Hot windows {axes['agg_hot_windows']:.0f}, liabilities "
            f"{axes['liabilities_total']:.0f}, CDR-H3 risk {axes['cdr_h3_len_risk']}. {wins[0] if wins else ''}")
