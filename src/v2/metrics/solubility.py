"""Solubility proxy: mean Kyte-Doolittle hydrophobicity of the Fv.

This is a homemade proxy, not CamSol or Protein-Sol. It averages
hydrophobicity over the whole variable region, so a hydrophobic CDR
is diluted by framework residues. Jain median is -0.327, p95 is -0.198.
No solubility assay exists in the Jain benchmark, so this axis is
untested by construction. It is reported, not trusted.
"""
from __future__ import annotations

from src.metrics import mean_hydrophobicity
from src.v2.metrics import MetricResult


def run(vh: str, vl: str, ctx: dict) -> MetricResult:
    kd = mean_hydrophobicity(vh + vl)
    return MetricResult(
        name="mean_kd",
        value=kd,
        lower_is_better=True,
        reason=f"Mean hydrophobicity {kd:.3f}. Jain median is -0.327, p95 is -0.198. "
               f"More positive means more water hating. This is an untested proxy, "
               f"not a solubility measurement.",
        details={"mean_kd": round(kd, 3)},
    )
