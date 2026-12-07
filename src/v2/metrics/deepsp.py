"""DeepSP SAP_pos_CDR: a learned HIC risk axis, shipped in v3.

This is the one DeepSP descriptor that beat v2 on BOTH Jain sets.
Measured 3 Dec 2026, TensorFlow 2.22.0, ANARCII port validated with
0 mismatches in 4352 positions against the repo ANARCI alignment:
- Jain 137: Spearman vs HIC rho 0.560, p 1.2e-12, oriented AUC 0.706.
- Jain 2024: Spearman vs HIC rho 0.649, p 2.5e-06, oriented AUC 0.745.
- v2 total score AUC on Jain 137 is 0.522. Both CIs sit above that.
- Median SAP_pos_CDR: good 28.88, not good 34.42 on Jain 137.

Scope: HIC only. vs AC-SINS rho 0.064 on Jain 137 and 0.166 on Jain
2024, neither significant. It does not predict binding, AC-SINS, or
good vs bad on its own. It is a HIC risk axis, lower is better.

This module does NOT run the DeepSP model. It reads a descriptor
value supplied in ctx under "deepsp_sap_pos_cdr", which comes from
experiments/deepsp/work/predict_deepsp.py. Without that value it
returns None, and the Pareto sort ignores the missing axis. That
keeps the ranker free of a TensorFlow dependency.

load_descriptor_map() reads a descriptor CSV and returns the values
keyed by full heavy and light chain sequence and by candidate name,
so the unified CLI can attach the right value to each candidate.
"""
from __future__ import annotations

import csv
from pathlib import Path

from src.v2.metrics import MetricResult


def load_descriptor_map(path: str | Path) -> tuple[dict, dict, list[str]]:
    """Read a DeepSP descriptor CSV.

    Accepted columns, case-insensitive: Name and SAP_pos_CDR are
    required. Heavy_Chain and Light_Chain are optional: when they
    are present, values are keyed by full heavy and light chain
    sequence as well as by name. A file with name, heavy, light,
    sap_pos_cdr also works. Returns (by_seq, by_name, errors), where
    by_seq maps (heavy, light) to the SAP_pos_CDR value and by_name
    maps the candidate name to it. Rows with a missing or non-numeric
    value are skipped and listed in errors, never silently treated
    as zero.
    """
    by_seq: dict[tuple[str, str], float] = {}
    by_name: dict[str, float] = {}
    errors: list[str] = []
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = {(f or "").strip().lower(): f for f in (reader.fieldnames or [])}
        name_col = fields.get("name")
        heavy_col = fields.get("heavy_chain") or fields.get("heavy")
        light_col = fields.get("light_chain") or fields.get("light")
        value_col = fields.get("sap_pos_cdr")
        if not name_col or not value_col:
            raise ValueError(
                f"{path} must have Name and SAP_pos_CDR columns, "
                f"found: {list(reader.fieldnames or [])}")
        for i, row in enumerate(reader, start=2):
            name = (row.get(name_col) or "").strip()
            try:
                value = float(row.get(value_col))
            except (TypeError, ValueError):
                errors.append(f"row {i} ({name or 'unnamed'}): SAP_pos_CDR is not a number")
                continue
            heavy = (row.get(heavy_col) or "").strip() if heavy_col else ""
            light = (row.get(light_col) or "").strip() if light_col else ""
            if heavy and light:
                by_seq[(heavy, light)] = value
            if name:
                by_name[name] = value
    return by_seq, by_name, errors


def run(vh: str, vl: str, ctx: dict) -> MetricResult:
    value = (ctx or {}).get("deepsp_sap_pos_cdr")
    if value is None:
        return MetricResult(
            name="sap_pos_cdr",
            value=None,
            lower_is_better=True,
            reason="No DeepSP descriptor supplied, so this axis is empty. "
                   "Run the DeepSP step to fill it.",
            details={"source": "DeepSP SAP_pos_CDR, Kalejaye et al 2024"},
        )
    value = float(value)
    return MetricResult(
        name="sap_pos_cdr",
        value=value,
        lower_is_better=True,
        reason=f"DeepSP SAP_pos_CDR {value:.1f}. Jain 137 median is 28.9 "
               f"for good and 34.4 for not good. Higher means worse HIC "
               f"retention, so lower is better. HIC only, not AC-SINS.",
        details={
            "sap_pos_cdr": value,
            "source": "DeepSP SAP_pos_CDR, Kalejaye et al 2024",
            "jain137_median_good": 28.88,
            "jain137_median_not_good": 34.42,
        },
    )
