"""CDR-H3 length risk: distance from the Jain median length of 12.

Found by the fixed motif finder in src/metrics.py, which now finds
CDR-H3 in 137 of 137 Jain antibodies, up from 122. If it is not found,
the value is None, which means missing, and the candidate is compared
on the other axes only. A detection failure never blocks a front 1
place and never scores 50.
"""
from __future__ import annotations

from src.metrics import cdr_h3
from src.v2.metrics import MetricResult

MEDIAN_LEN = 12


def run(vh: str, vl: str, ctx: dict) -> MetricResult:
    h3 = cdr_h3(vh)
    if not h3["found"] or h3["length"] is None:
        return MetricResult(
            name="cdr_h3_len_risk",
            value=None,
            lower_is_better=True,
            reason="CDR-H3 not found by the motif finder. Missing, not scored. "
                   "Check the sequence by hand or number it with ANARCII.",
            details={"cdr_h3_len": "", "cdr_h3_seq": "", "cdr_h3_found": False},
        )
    risk = abs(h3["length"] - MEDIAN_LEN)
    return MetricResult(
        name="cdr_h3_len_risk",
        value=float(risk),
        lower_is_better=True,
        reason=f"CDR-H3 is {h3['length']} residues ({h3['sequence']}). Jain median is 12, "
               f"p5 8, p95 18. Longer CDR-H3 goes with worse HIC on Jain.",
        details={"cdr_h3_len": h3["length"], "cdr_h3_seq": h3["sequence"], "cdr_h3_found": True},
    )
