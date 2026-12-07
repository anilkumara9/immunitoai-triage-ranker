"""Chemical liabilities: motif count plus methionine count, with positions.

Counts NG, NS deamidation; DG, DS isomerisation; DP acid cleavage;
N-glycosylation sequons; and every methionine as an oxidation site.
One asparagine is counted once even if it is both a motif and a
sequon. Context is not modelled: a motif in a buried framework strand
counts the same as one in an exposed CDR loop, which overstates
framework risk. Positions are kept so a human can check each one.
"""
from __future__ import annotations

from src.metrics import liabilities
from src.v2.metrics import MetricResult


def run(vh: str, vl: str, ctx: dict) -> MetricResult:
    all_liab = liabilities(vh, "H") + (liabilities(vl, "L") if vl else [])
    motif = [x for x in all_liab if x["type"] != "oxidation"]
    met = [x for x in all_liab if x["type"] == "oxidation"]
    positions = "; ".join(f"{x['chain']}{x['position']}:{x['motif']}" for x in all_liab)
    return MetricResult(
        name="liabilities_total",
        value=float(len(all_liab)),
        lower_is_better=True,
        reason=f"{len(motif)} motif liabilities and {len(met)} methionines. "
               f"Jain median is 2 motifs, p95 is 6. Positions are in the CSV, "
               f"check CDR ones first, framework ones matter less.",
        details={
            "motif_count": len(motif),
            "met_count": len(met),
            "positions": positions,
        },
    )
