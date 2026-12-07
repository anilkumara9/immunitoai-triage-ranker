"""Candidate card: one page per antibody, in plain words.

A card shows the Pareto front, the triage action, every axis with its
reason, every hard flag, and what to do next. It is the unit a human
reads before spending synthesis money. No total score is shown as a
headline: the front and the flags are the headline.
"""
from __future__ import annotations

from src.v2.ranker import triage_reason


def candidate_card(cand: dict) -> str:
    """One candidate as a Markdown page."""
    axes = cand["axes"]
    details = cand["details"]
    reasons = cand["reasons"]
    lines = [
        f"# Candidate card: {cand['name']}",
        "",
        f"**Front {cand['pareto_front']}**, action: **{cand['action']}**. "
        f"Dominated by {cand['dominated_by']} other candidates.",
        "",
        f"Total score (secondary only): {cand['total_score']}. "
        f"Equal-weight total: {cand['equal_total']}. Do not use either to drop a candidate.",
        "",
        "## Flags",
        "",
    ]
    if cand["flags"]:
        lines += [f"- {flag}" for flag in cand["flags"]]
    else:
        lines.append("No hard flags.")
    lines += ["", "## Axes (lower is better on every axis)", ""]
    for axis in ("agg_hot_windows", "mean_kd", "liabilities_total",
                 "acsins_charge_risk", "hic_charge_risk", "cdr_h3_len_risk", "humanness",
                 "sap_pos_cdr"):
        value = axes[axis]
        if value is None:
            shown = "not measured (no DeepSP descriptor supplied)" if axis == "sap_pos_cdr" else "not measured"
        elif isinstance(value, float):
            shown = f"{value:.2f}"
        else:
            shown = str(value)
        lines.append(f"- **{axis}**: {shown}. {reasons[axis]}")
    lines += ["", "## Evidence", ""]
    lines.append(f"- VH {cand['vh_len']} residues ({cand['vh_method']}), "
                 f"VL {cand['vl_len']} residues ({cand['vl_method']}).")
    lines.append(f"- Hot window positions: {details['agg_hot_windows'].get('hot_positions', '') or 'none'}.")
    lines.append(f"- Liability positions: {details['liabilities_total'].get('positions', '') or 'none'}.")
    h3 = details["cdr_h3_len_risk"]
    lines.append(f"- CDR-H3: {h3.get('cdr_h3_seq') or 'not found'} "
                 f"(length {h3.get('cdr_h3_len') or 'unknown'}).")
    hum = details["humanness"]
    if hum.get("mean_identity") != "" and hum.get("mean_identity") is not None:
        lines.append(f"- Closest human germlines: VH {hum.get('vh_germline')} "
                     f"({hum.get('vh_identity')}%), VL {hum.get('vl_germline')} "
                     f"({hum.get('vl_identity')}%).")
    lines += ["", "## What to do next", ""]
    if cand["action"] == "make first":
        lines.append("No hard flag and nobody dominates it. Make it first, "
                     "but remember the ranker has not predicted any lab assay.")
    elif cand["action"] == "review flags first":
        lines.append("It is on the front, but it carries flags. Read each flag, "
                     "decide if it is real for this target, then make it or fix it.")
    elif cand["action"] == "later":
        lines.append("Other candidates dominate it on every axis. Make it only if "
                     "those candidates fail for a reason the axes do not see, such as binding.")
    else:
        lines.append("Dominated by many candidates. Do not make it unless a human "
                     "reason overrules the axes. Do not drop it from the record.")
    lines.append("")
    lines.append(triage_reason(cand))
    return "\n".join(lines) + "\n"
