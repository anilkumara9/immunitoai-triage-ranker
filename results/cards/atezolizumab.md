# Candidate card: atezolizumab

**Front 1**, action: **make first**. Dominated by 0 other candidates.

Total score (secondary only): 87. Equal-weight total: 89. Do not use either to drop a candidate.

## Flags

No hard flags.

## Axes (lower is better on every axis)

- **agg_hot_windows**: 2.00. 2 hydrophobic windows (VH 2, VL 0). Jain median is 3, p95 is 8. More windows means more clumping risk, but this proxy pointed the wrong way on Jain AC-SINS, so treat it as weak evidence.
- **mean_kd**: -0.23. Mean hydrophobicity -0.232. Jain median is -0.327, p95 is -0.198. More positive means more water hating. This is an untested proxy, not a solubility measurement.
- **liabilities_total**: 5.00. 3 motif liabilities and 2 methionines. Jain median is 2 motifs, p95 is 6. Positions are in the CSV, check CDR ones first, framework ones matter less.
- **acsins_charge_risk**: 0.69. Fv charge 0.7 (VH -0.1, VL 0.8), pI 7.93. Absolute charge 0.7: higher absolute charge goes with worse AC-SINS on Jain. Jain charge p5 -3.29, p95 5.65.
- **hic_charge_risk**: -0.69. Fv charge 0.7. Higher charge goes with lower HIC on Jain, so this axis rewards charge. It fights the AC-SINS axis on purpose: that trade-off is the point, not a bug.
- **cdr_h3_len_risk**: 1.00. CDR-H3 is 11 residues (ARRHWPGGFDY). Jain median is 12, p5 8, p95 18. Longer CDR-H3 goes with worse HIC on Jain.
- **humanness**: -86.02. Closest human germline identity: VH 85.7% (IGHV3-23D), VL 86.3% (IGKV1D-7-1). Mean 86.0%. Higher is more human-like. This is whole-V identity, CDRs included, and it is not an immunogenicity proof.
- **sap_pos_cdr**: not measured (no DeepSP descriptor supplied). No DeepSP descriptor supplied, so this axis is empty. Run the DeepSP step to fill it.

## Evidence

- VH 118 residues (fr4-motif), VL 107 residues (fr4-motif).
- Hot window positions: H112; H113.
- Liability positions: H31:DS; H62:DS; H83:M; H84:NS; L4:M.
- CDR-H3: ARRHWPGGFDY (length 11).
- Closest human germlines: VH IGHV3-23D (85.7%), VL IGKV1D-7-1 (86.3%).

## What to do next

No hard flag and nobody dominates it. Make it first, but remember the ranker has not predicted any lab assay.

Front 1, make first. no hard flags. Hot windows 2, liabilities 5, CDR-H3 risk 1.0. charge 0.7 (helps HIC, hurts AC-SINS)
