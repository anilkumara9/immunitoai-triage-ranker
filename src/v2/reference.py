"""Real reference distributions, computed from Jain 137, not claimed.

Computed 3 Dec 2026 with: python3 scripts/compute_reference.py
That script loads data/raw/*.csv, scores every antibody with the fixed
metrics in src/metrics.py, and prints percentiles. The benchmark
(src/v2/benchmark.py) recomputes them and fails loudly if they drift.

Jain 137 is 137 clinical-stage antibodies from Jain et al. 2017, PNAS
114(5):944-949. All 137 reached the clinic, so this is a survivor
distribution, not a failure distribution. A value outside p5 to p95
is unusual for a clinical antibody. It is not proof of failure.

Weights, for the secondary total score only: aggregation 30, solubility
25, liabilities 20, charge 15, CDR-H3 10. They are arbitrary, not
fitted, not justified by any source. The sensitivity check in
results/benchmark_v2.md shows what happens with equal weights.
"""
from __future__ import annotations

# Each entry: (p5, median, p95) on Jain 137, computed 3 Dec 2026.
REFERENCE = {
    "hot_windows": (0.0, 3.0, 8.0),
    "mean_kd": (-0.457, -0.327, -0.198),
    "fv_charge": (-3.29, 1.61, 5.65),
    "fv_pi": (5.25, 8.51, 9.56),
    "cdr_h3_length": (8.0, 12.0, 18.2),
    "motif_liabilities": (0.0, 2.0, 6.0),
    "met_count": (1.0, 3.0, 6.0),
}

WEIGHTS = {"aggregation": 30, "solubility": 25, "liabilities": 20, "charge": 15, "cdr": 10}

# Hard flag cuts, taken from the percentiles above.
FLAG_HOT_WINDOWS = 8
FLAG_MEAN_KD = -0.198
FLAG_MOTIF = 6
FLAG_CHARGE_LOW = -3.29
FLAG_CHARGE_HIGH = 5.65
FLAG_PI_LOW = 5.25
FLAG_PI_HIGH = 9.56
FLAG_CDR_LEN_LOW = 8
FLAG_CDR_LEN_HIGH = 18
# Humanness flag cut is set from the Thera-SAbDab sample in the
# benchmark, not from Jain. It is filled in by benchmark_v2.md and
# recorded there. Until a run sets it, no humanness flag fires.
FLAG_HUMANNESS_IDENTITY = None
# DeepSP SAP_pos_CDR flag cut: the Jain 137 median for not-good
# antibodies, 34.42, from results/deepsp_v3.md. Above this, a
# candidate carries a HIC risk flag. HIC only, not AC-SINS.
FLAG_DEEPSP_SAP_POS_CDR = 34.42
