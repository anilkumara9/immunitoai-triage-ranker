"""Aggregation proxy: hydrophobic window count, per chain.

This is a homemade proxy, not Aggrescan, TANGO, SAP, or Aggrescan3D.
It counts 5-residue windows with mean Kyte-Doolittle over 2.0, scored
separately on VH and VL so no window spans the VH/VL junction. On
Jain 137 it points the wrong way against AC-SINS (rho -0.177), so it
is reported as a proxy with its own correlation in the benchmark, and
it never decides anything alone.
"""
from __future__ import annotations

from src.metrics import aggregation_windows
from src.v2.metrics import MetricResult


def run(vh: str, vl: str, ctx: dict) -> MetricResult:
    agg_h = aggregation_windows(vh) if vh else {"hot_windows": 0, "max_window": 0.0, "hot_positions": []}
    agg_l = aggregation_windows(vl) if vl else {"hot_windows": 0, "max_window": 0.0, "hot_positions": []}
    hot = agg_h["hot_windows"] + agg_l["hot_windows"]
    positions = [f"H{p}" for p in agg_h["hot_positions"]] + [f"L{p}" for p in agg_l["hot_positions"]]
    return MetricResult(
        name="agg_hot_windows",
        value=float(hot),
        lower_is_better=True,
        reason=f"{hot} hydrophobic windows (VH {agg_h['hot_windows']}, VL {agg_l['hot_windows']}). "
               f"Jain median is 3, p95 is 8. More windows means more clumping risk, "
               f"but this proxy pointed the wrong way on Jain AC-SINS, so treat it as weak evidence.",
        details={
            "hot_vh": agg_h["hot_windows"],
            "hot_vl": agg_l["hot_windows"],
            "max_window": max(agg_h["max_window"], agg_l["max_window"]),
            "hot_positions": "; ".join(positions),
        },
    )
