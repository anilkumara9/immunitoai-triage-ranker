"""Charge as a trade-off, not one number. Two metrics from one charge.

On Jain 137, Fv net charge helps HIC (rho -0.291: higher charge,
lower HIC, good) and hurts AC-SINS (rho +0.325: higher charge,
higher self association, bad). So charge is reported as two axes:
- acsins_charge_risk: absolute Fv charge. Lower is better for AC-SINS.
- hic_charge_risk: negative Fv charge. Lower is better for HIC, which
  means a higher real charge scores better here.
A candidate that is good on one and bad on the other sits on the
Pareto front instead of being averaged away. Fv charge is the sum of
two per-chain charges, each with its own termini. Cysteine is left
out: the conserved cysteines are disulfide bonded.
"""
from __future__ import annotations

from src.metrics import fv_charge, fv_isoelectric_point, net_charge
from src.v2.metrics import MetricResult


def _charge(vh: str, vl: str) -> tuple[float, float, float, float]:
    charge = fv_charge(vh, vl)
    vh_c = net_charge(vh) if vh else 0.0
    vl_c = net_charge(vl) if vl else 0.0
    pi = fv_isoelectric_point(vh, vl)
    return charge, vh_c, vl_c, pi


def run(vh: str, vl: str, ctx: dict) -> MetricResult:
    """AC-SINS direction: absolute charge. Lower is better."""
    charge, vh_c, vl_c, pi = _charge(vh, vl)
    return MetricResult(
        name="acsins_charge_risk",
        value=abs(charge),
        lower_is_better=True,
        reason=f"Fv charge {charge:.1f} (VH {vh_c:.1f}, VL {vl_c:.1f}), pI {pi:.2f}. "
               f"Absolute charge {abs(charge):.1f}: higher absolute charge goes with "
               f"worse AC-SINS on Jain. Jain charge p5 -3.29, p95 5.65.",
        details={"fv_charge": round(charge, 2), "vh_charge": round(vh_c, 2),
                 "vl_charge": round(vl_c, 2), "fv_pi": round(pi, 2)},
    )


def run_hic(vh: str, vl: str, ctx: dict) -> MetricResult:
    """HIC direction: negative charge. Lower is better, so higher real charge wins."""
    charge, vh_c, vl_c, pi = _charge(vh, vl)
    return MetricResult(
        name="hic_charge_risk",
        value=-charge,
        lower_is_better=True,
        reason=f"Fv charge {charge:.1f}. Higher charge goes with lower HIC on Jain, "
               f"so this axis rewards charge. It fights the AC-SINS axis on purpose: "
               f"that trade-off is the point, not a bug.",
        details={"fv_charge": round(charge, 2)},
    )
