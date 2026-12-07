"""Hard flags: values outside the clinical range, from real percentiles.

Every cut below is a Jain 137 percentile from src/v2/reference.py,
computed 3 Dec 2026. A flag is a veto for "make first", not a weight:
a flagged candidate can still be front 1, but its action is
"review flags first", never "make first". A flag never drops a
candidate on its own. No flag fires for a CDR-H3 that was not found:
a detection failure is missing data, not a molecular defect.
"""
from __future__ import annotations

from src.v2.reference import (
    FLAG_CDR_LEN_HIGH,
    FLAG_CDR_LEN_LOW,
    FLAG_CHARGE_HIGH,
    FLAG_CHARGE_LOW,
    FLAG_DEEPSP_SAP_POS_CDR,
    FLAG_HOT_WINDOWS,
    FLAG_HUMANNESS_IDENTITY,
    FLAG_MEAN_KD,
    FLAG_MOTIF,
    FLAG_PI_HIGH,
    FLAG_PI_LOW,
)


def hard_flags(result: dict) -> list[str]:
    """result is a v2 candidate dict from ranker.score_candidate_v2."""
    flags: list[str] = []
    axes = result["axes"]
    if axes["agg_hot_windows"] is not None and axes["agg_hot_windows"] > FLAG_HOT_WINDOWS:
        flags.append("many aggregation hotspots")
    if axes["mean_kd"] is not None and axes["mean_kd"] > FLAG_MEAN_KD:
        flags.append("high mean hydrophobicity")
    if axes["liabilities_total"] is not None and result["details"]["liabilities_total"]["motif_count"] > FLAG_MOTIF:
        flags.append("many chemical liabilities")
    charge = result["details"]["acsins_charge_risk"]["fv_charge"]
    if charge < FLAG_CHARGE_LOW or charge > FLAG_CHARGE_HIGH:
        flags.append("net charge outside clinical range")
    pi = result["details"]["acsins_charge_risk"]["fv_pi"]
    if pi < FLAG_PI_LOW or pi > FLAG_PI_HIGH:
        flags.append("pI outside clinical range")
    h3len = result["details"]["cdr_h3_len_risk"].get("cdr_h3_len")
    if h3len != "" and h3len is not None and (h3len > FLAG_CDR_LEN_HIGH or h3len < FLAG_CDR_LEN_LOW):
        flags.append("CDR-H3 length outlier")
    if result["details"]["liabilities_total"]["positions"] and "M" in (result["details"]["cdr_h3_len_risk"].get("cdr_h3_seq") or ""):
        flags.append("methionine in CDR-H3")
    if FLAG_HUMANNESS_IDENTITY is not None:
        mean_id = result["details"]["humanness"].get("mean_identity")
        if mean_id != "" and mean_id is not None and mean_id < FLAG_HUMANNESS_IDENTITY:
            flags.append("low human germline identity")
    sap = axes.get("sap_pos_cdr")
    if sap is not None and sap > FLAG_DEEPSP_SAP_POS_CDR:
        flags.append("high DeepSP SAP_pos_CDR (HIC risk)")
    return flags
