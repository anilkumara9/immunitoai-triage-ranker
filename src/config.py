"""Single config for the triage ranker.

All thresholds, weights, and file paths live in config.json at the
repo root. This module loads that file. DEFAULTS below is a copy of
the same values, used only when config.json is missing, so there is
no hidden default that differs from the file. A test checks that
config.json and DEFAULTS are identical, and that the weights and
flag cuts match src/ranker.py and src/v2/reference.py.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CONFIG_PATH = ROOT / "config.json"

DEFAULTS = {
    "version": "3.1.0",
    "weights": {"aggregation": 30, "solubility": 25, "liabilities": 20, "charge": 15, "cdr": 10},
    "pareto_axes": ["agg_hot_windows", "liabilities_total", "acsins_charge_risk"],
    "flag_cuts": {
        "hot_windows": 8,
        "mean_kd": -0.198,
        "motif_liabilities": 6,
        "charge_low": -3.29,
        "charge_high": 5.65,
        "pi_low": 5.25,
        "pi_high": 9.56,
        "cdr_len_low": 8,
        "cdr_len_high": 18,
        "deepsp_sap_pos_cdr": 34.42,
    },
    "reference_percentiles": {
        "hot_windows": [0.0, 3.0, 8.0],
        "mean_kd": [-0.457, -0.327, -0.198],
        "fv_charge": [-3.29, 1.61, 5.65],
        "fv_pi": [5.25, 8.51, 9.56],
        "cdr_h3_length": [8.0, 12.0, 18.2],
        "motif_liabilities": [0.0, 2.0, 6.0],
        "met_count": [1.0, 3.0, 6.0],
    },
    "max_mb": 50,
    "paths": {
        "germline": "data/reference/human_germline_v.fasta",
        "targets": "data/targets.csv",
        "benchmark_output": "results/benchmark_v2.md",
        "examples": "examples/therapeutics.fasta",
        "deepsp_jain137": "results/deepsp_jain137.csv",
        "deepsp_jain2024": "results/deepsp_jain2024.csv",
        "deepsp_therapeutics": "results/deepsp_therapeutics.csv",
    },
    "deepsp": {
        "column": "SAP_pos_CDR",
        "median_good": 28.88,
        "median_not_good": 34.42,
        "flag_cut": 34.42,
        "hic_only": True,
        "auc_jain137": 0.706,
        "auc_jain2024": 0.745,
        "hic_rho_jain137": 0.56,
        "hic_rho_jain2024": 0.649,
    },
}


def load_config(path: str | Path | None = None) -> dict:
    """Load config.json, or DEFAULTS if the file is missing.

    A path may be given with --config. The returned dict is a copy,
    so callers cannot change the loaded config by accident.
    """
    target = Path(path) if path else CONFIG_PATH
    if target.exists():
        with open(target) as handle:
            return json.load(handle)
    return copy.deepcopy(DEFAULTS)


def config_version(path: str | Path | None = None) -> str:
    return str(load_config(path).get("version", "unknown"))
