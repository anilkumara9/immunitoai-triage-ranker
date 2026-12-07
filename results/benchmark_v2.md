# Benchmark v2

Run with `python3 -m src.cli benchmark` or `python3 -m src.v2.benchmark`. Every number below comes from that run. No weights were fitted after seeing the test data. The total score is reported only as a secondary sort. The main output is the Pareto front, the per-axis scores, and the hard flags.

Config used: config.json version 3.1.0.

## What changed since v1

- CDR-H3 finder: missed 15 of 137 in v1, misses 0 of 137 in v2 (see below).
- Variable domain cut: fixed 120/107 in v1, framework 4 motif cut in v2. Max error on the 10 KEGG full length examples is reported below.
- Charge is two axes now (HIC direction and AC-SINS direction), not one subscore.
- Humanness is a real axis now: mean identity to the closest human germline V gene.
- Verdicts are gone. Triage actions are: make first, review flags first, later, deprioritise.
- Thresholds are real Jain percentiles, recomputed in this run and checked against src/v2/reference.py.

Config: config.json version 3.1.0, weights {'aggregation': 30, 'cdr': 10, 'charge': 15, 'liabilities': 20, 'solubility': 25}, pareto axes ['agg_hot_windows', 'liabilities_total', 'acsins_charge_risk']
Germline reference: 129 human V genes
Jain 137 antibodies: 137
CDR-H3 missed with fixed finder: 0/137
Reference percentiles recomputed: match stored values.
Good (HIC under 10 and AC-SINS under 5): 54/137 (39.4 percent)

Per-assay Spearman and AUC on Jain 137 (total score, higher is better):
  HIC: rho 0.027, p 0.7575 (negative is good)
  ACSINS: rho 0.016, p 0.853 (negative is good)
  CSIBLI: rho 0.058, p 0.5039 (negative is good)
  SAS: rho -0.024, p 0.7831 (negative is good)
  SGACSINS: rho 0.061, p 0.4771 (positive is good)
  AUC total score vs good: 0.522
  AUC equal-weight total vs good: 0.534
  AUC Pareto front rank vs good (lower front is better): 0.574
  Per-axis Spearman vs each assay (axes are lower-is-better except humanness, which is stored negated):
  agg_hot_windows: HIC 0.107 (p 0.214), ACSINS -0.173 (p 0.0427), CSIBLI -0.186 (p 0.0294), SAS 0.096 (p 0.263), SGACSINS -0.053 (p 0.536)
  mean_kd: HIC 0.148 (p 0.0833), ACSINS -0.013 (p 0.878), CSIBLI -0.002 (p 0.98), SAS -0.049 (p 0.568), SGACSINS -0.106 (p 0.216)
  liabilities_total: HIC -0.163 (p 0.0575), ACSINS 0.004 (p 0.967), CSIBLI 0.003 (p 0.976), SAS -0.144 (p 0.0923), SGACSINS 0.073 (p 0.398)
  acsins_charge_risk: HIC -0.343 (p 3.98e-05), ACSINS 0.211 (p 0.0135), CSIBLI 0.213 (p 0.0126), SAS -0.036 (p 0.674), SGACSINS 0.058 (p 0.497)
  hic_charge_risk: HIC 0.295 (p 0.000466), ACSINS -0.324 (p 0.000113), CSIBLI -0.303 (p 0.000324), SAS 0.022 (p 0.797), SGACSINS -0.074 (p 0.389)
  cdr_h3_len_risk: HIC 0.195 (p 0.0227), ACSINS 0.126 (p 0.141), CSIBLI 0.021 (p 0.806), SAS 0.053 (p 0.538), SGACSINS -0.071 (p 0.407)
  humanness: HIC -0.080 (p 0.355), ACSINS -0.129 (p 0.133), CSIBLI -0.187 (p 0.0287), SAS -0.059 (p 0.494), SGACSINS 0.068 (p 0.427)

Top 10 percent by total score: n=13, 7 good (53.8 percent), base 39.4 percent, enrichment 1.37x, binomial p 0.2156, Wilson 95 percent CI 29.1 to 76.8 percent
Front 1: n=13, 4 good (30.8 percent), base 39.4 percent, enrichment 0.78x, binomial p 0.8204, Wilson 95 percent CI 12.7 to 57.6 percent

Pareto axis count check (measured, this run):
  all 7 axes: front 1 holds 123/137
  4 axes (agg, liabilities, both charge directions): front 1 holds 104/137
  3 axes (agg, liabilities, AC-SINS charge, the sort used): front 1 holds 13/137
Triage actions on Jain 137 (good rate per action):
  make first: n=9, 3 good (33.3 percent)
  review flags first: n=4, 1 good (25.0 percent)
  later: n=30, 7 good (23.3 percent)
  deprioritise: n=94, 43 good (45.7 percent)
False negative rate (good antibodies deprioritised): 0.796
Good antibodies in front 1: 4/54

Weight sensitivity: equal weights vs current weights, rank rho 0.954 (p 1.26e-72), top-13 overlap 10/13

Similarity groups at 90 percent VH identity: 135 groups from 137 antibodies. Almost every antibody is its own group, so this split is close to a random split.
  group half A: n=69, HIC Spearman rho -0.101
  group half B: n=68, HIC Spearman rho 0.170

Jain 2024 assessment antibodies: 43
Overlap with Jain 137: 0 (held out by study)
Good in Jain 2024: 10/43 (23.3 percent)
  Jain 2024 HIC: total score rho -0.116, p 0.4578
  Jain 2024 ACSINS: total score rho 0.322, p 0.03553
  Jain 2024 top 10 percent by total: n=4, 0 good, enrichment 0.00x, binomial p 1
  Jain 2024 front 1: n=7, 0 good (0.0 percent)

Variable domain cut error on the 10 KEGG full length examples:
  trastuzumab VH: true end 120, new cut 120 (fr4-motif), error +0
  trastuzumab VL: true end 107, new cut 107 (fr4-motif), error +0
  pembrolizumab VH: true end 120, new cut 120 (fr4-motif), error +0
  pembrolizumab VL: true end 111, new cut 111 (fr4-motif), error +0
  nivolumab VH: true end 113, new cut 113 (fr4-motif), error +0
  nivolumab VL: true end 107, new cut 107 (fr4-motif), error +0
  adalimumab VH: true end 121, new cut 121 (fr4-motif), error +0
  adalimumab VL: true end 107, new cut 107 (fr4-motif), error +0
  cetuximab VH: true end 119, new cut 119 (fr4-motif), error +0
  cetuximab VL: true end 107, new cut 107 (fr4-motif), error +0
  ipilimumab VH: true end 118, new cut 118 (fr4-motif), error +0
  ipilimumab VL: true end 108, new cut 108 (fr4-motif), error +0
  atezolizumab VH: true end 118, new cut 118 (fr4-motif), error +0
  atezolizumab VL: true end 107, new cut 107 (fr4-motif), error +0
  durvalumab VH: true end 121, new cut 121 (fr4-motif), error +0
  durvalumab VL: true end 108, new cut 108 (fr4-motif), error +0
  avelumab VH: true end 120, new cut 120 (fr4-motif), error +0
  avelumab VL: true end 110, new cut 110 (fr4-motif), error +0
  cemiplimab VH: true end 117, new cut 117 (fr4-motif), error +0
  cemiplimab VL: true end 107, new cut 107 (fr4-motif), error +0
  Max absolute error: 0 residues. Fixed fallback used on 0/20 chains.

Humanness (mean germline identity, percent):
  Jain 137: median 84.9, p5 63.8, p95 97.1
  Thera-SAbDab sample (n=150): median 89.1, p5 60.7, p95 97.5
  Cetuximab was not in the first 150 Thera-SAbDab rows, so no chimeric check there. The KEGG examples check below covers it.

Lab feedback on Jain 137 (good = pass, not good = fail):
  Front 1 holds 13 candidates, 9 real failures.
  Real passes deprioritised: 43.
  Flag 'many aggregation hotspots': flagged 4, 4 failed, precision 1.0, recall 0.048
  Flag 'many chemical liabilities': flagged 2, 2 failed, precision 1.0, recall 0.024
  Flag 'CDR-H3 length outlier': flagged 12, 9 failed, precision 0.75, recall 0.108
  Flag 'high mean hydrophobicity': flagged 8, 6 failed, precision 0.75, recall 0.072
  Flag 'net charge outside clinical range': flagged 13, 9 failed, precision 0.692, recall 0.108
  Flag 'methionine in CDR-H3': flagged 36, 24 failed, precision 0.667, recall 0.289
  Flag 'pI outside clinical range': flagged 14, 7 failed, precision 0.5, recall 0.084

Verdict
  Total score AUC is 0.522. Pareto front rank AUC is 0.574. 0.50 is random. Neither predicts good antibodies on Jain 137.
  Front 1 enrichment is 0.78x. Below 1.0 means front 1 holds fewer good antibodies than random. The Pareto front shows trade-offs, it does not find winners.
  False negative rate is 0.796: that share of good antibodies sits in 'deprioritise'. Do not drop a candidate because it is not on front 1.
  What did improve: CDR-H3 is found in 137 of 137 (was 122), the variable domain cut is exact on all 20 KEGG chains (was off by up to 7 residues), humanness is a real axis, thresholds are real percentiles, and every flag now carries a measured precision and recall. What did not improve: the ranking itself. The total score, the equal-weight total, and the Pareto front all fail to separate good from not good on Jain 137 and on Jain 2024. Use v2 to order reading and to flag risks, never to drop a candidate.

## Run log

```
Config: config.json version 3.1.0, weights {'aggregation': 30, 'cdr': 10, 'charge': 15, 'liabilities': 20, 'solubility': 25}, pareto axes ['agg_hot_windows', 'liabilities_total', 'acsins_charge_risk']
Germline reference: 129 human V genes
Jain 137 antibodies: 137
CDR-H3 missed with fixed finder: 0/137
Reference percentiles recomputed: match stored values.
Good (HIC under 10 and AC-SINS under 5): 54/137 (39.4 percent)

Per-assay Spearman and AUC on Jain 137 (total score, higher is better):
  HIC: rho 0.027, p 0.7575 (negative is good)
  ACSINS: rho 0.016, p 0.853 (negative is good)
  CSIBLI: rho 0.058, p 0.5039 (negative is good)
  SAS: rho -0.024, p 0.7831 (negative is good)
  SGACSINS: rho 0.061, p 0.4771 (positive is good)
  AUC total score vs good: 0.522
  AUC equal-weight total vs good: 0.534
  AUC Pareto front rank vs good (lower front is better): 0.574
  Per-axis Spearman vs each assay (axes are lower-is-better except humanness, which is stored negated):
  agg_hot_windows: HIC 0.107 (p 0.214), ACSINS -0.173 (p 0.0427), CSIBLI -0.186 (p 0.0294), SAS 0.096 (p 0.263), SGACSINS -0.053 (p 0.536)
  mean_kd: HIC 0.148 (p 0.0833), ACSINS -0.013 (p 0.878), CSIBLI -0.002 (p 0.98), SAS -0.049 (p 0.568), SGACSINS -0.106 (p 0.216)
  liabilities_total: HIC -0.163 (p 0.0575), ACSINS 0.004 (p 0.967), CSIBLI 0.003 (p 0.976), SAS -0.144 (p 0.0923), SGACSINS 0.073 (p 0.398)
  acsins_charge_risk: HIC -0.343 (p 3.98e-05), ACSINS 0.211 (p 0.0135), CSIBLI 0.213 (p 0.0126), SAS -0.036 (p 0.674), SGACSINS 0.058 (p 0.497)
  hic_charge_risk: HIC 0.295 (p 0.000466), ACSINS -0.324 (p 0.000113), CSIBLI -0.303 (p 0.000324), SAS 0.022 (p 0.797), SGACSINS -0.074 (p 0.389)
  cdr_h3_len_risk: HIC 0.195 (p 0.0227), ACSINS 0.126 (p 0.141), CSIBLI 0.021 (p 0.806), SAS 0.053 (p 0.538), SGACSINS -0.071 (p 0.407)
  humanness: HIC -0.080 (p 0.355), ACSINS -0.129 (p 0.133), CSIBLI -0.187 (p 0.0287), SAS -0.059 (p 0.494), SGACSINS 0.068 (p 0.427)

Top 10 percent by total score: n=13, 7 good (53.8 percent), base 39.4 percent, enrichment 1.37x, binomial p 0.2156, Wilson 95 percent CI 29.1 to 76.8 percent
Front 1: n=13, 4 good (30.8 percent), base 39.4 percent, enrichment 0.78x, binomial p 0.8204, Wilson 95 percent CI 12.7 to 57.6 percent

Pareto axis count check (measured, this run):
  all 7 axes: front 1 holds 123/137
  4 axes (agg, liabilities, both charge directions): front 1 holds 104/137
  3 axes (agg, liabilities, AC-SINS charge, the sort used): front 1 holds 13/137
Triage actions on Jain 137 (good rate per action):
  make first: n=9, 3 good (33.3 percent)
  review flags first: n=4, 1 good (25.0 percent)
  later: n=30, 7 good (23.3 percent)
  deprioritise: n=94, 43 good (45.7 percent)
False negative rate (good antibodies deprioritised): 0.796
Good antibodies in front 1: 4/54

Weight sensitivity: equal weights vs current weights, rank rho 0.954 (p 1.26e-72), top-13 overlap 10/13

Similarity groups at 90 percent VH identity: 135 groups from 137 antibodies. Almost every antibody is its own group, so this split is close to a random split.
  group half A: n=69, HIC Spearman rho -0.101
  group half B: n=68, HIC Spearman rho 0.170

Jain 2024 assessment antibodies: 43
Overlap with Jain 137: 0 (held out by study)
Good in Jain 2024: 10/43 (23.3 percent)
  Jain 2024 HIC: total score rho -0.116, p 0.4578
  Jain 2024 ACSINS: total score rho 0.322, p 0.03553
  Jain 2024 top 10 percent by total: n=4, 0 good, enrichment 0.00x, binomial p 1
  Jain 2024 front 1: n=7, 0 good (0.0 percent)

Variable domain cut error on the 10 KEGG full length examples:
  trastuzumab VH: true end 120, new cut 120 (fr4-motif), error +0
  trastuzumab VL: true end 107, new cut 107 (fr4-motif), error +0
  pembrolizumab VH: true end 120, new cut 120 (fr4-motif), error +0
  pembrolizumab VL: true end 111, new cut 111 (fr4-motif), error +0
  nivolumab VH: true end 113, new cut 113 (fr4-motif), error +0
  nivolumab VL: true end 107, new cut 107 (fr4-motif), error +0
  adalimumab VH: true end 121, new cut 121 (fr4-motif), error +0
  adalimumab VL: true end 107, new cut 107 (fr4-motif), error +0
  cetuximab VH: true end 119, new cut 119 (fr4-motif), error +0
  cetuximab VL: true end 107, new cut 107 (fr4-motif), error +0
  ipilimumab VH: true end 118, new cut 118 (fr4-motif), error +0
  ipilimumab VL: true end 108, new cut 108 (fr4-motif), error +0
  atezolizumab VH: true end 118, new cut 118 (fr4-motif), error +0
  atezolizumab VL: true end 107, new cut 107 (fr4-motif), error +0
  durvalumab VH: true end 121, new cut 121 (fr4-motif), error +0
  durvalumab VL: true end 108, new cut 108 (fr4-motif), error +0
  avelumab VH: true end 120, new cut 120 (fr4-motif), error +0
  avelumab VL: true end 110, new cut 110 (fr4-motif), error +0
  cemiplimab VH: true end 117, new cut 117 (fr4-motif), error +0
  cemiplimab VL: true end 107, new cut 107 (fr4-motif), error +0
  Max absolute error: 0 residues. Fixed fallback used on 0/20 chains.

Humanness (mean germline identity, percent):
  Jain 137: median 84.9, p5 63.8, p95 97.1
  Thera-SAbDab sample (n=150): median 89.1, p5 60.7, p95 97.5
  Cetuximab was not in the first 150 Thera-SAbDab rows, so no chimeric check there. The KEGG examples check below covers it.

Lab feedback on Jain 137 (good = pass, not good = fail):
  Front 1 holds 13 candidates, 9 real failures.
  Real passes deprioritised: 43.
  Flag 'many aggregation hotspots': flagged 4, 4 failed, precision 1.0, recall 0.048
  Flag 'many chemical liabilities': flagged 2, 2 failed, precision 1.0, recall 0.024
  Flag 'CDR-H3 length outlier': flagged 12, 9 failed, precision 0.75, recall 0.108
  Flag 'high mean hydrophobicity': flagged 8, 6 failed, precision 0.75, recall 0.072
  Flag 'net charge outside clinical range': flagged 13, 9 failed, precision 0.692, recall 0.108
  Flag 'methionine in CDR-H3': flagged 36, 24 failed, precision 0.667, recall 0.289
  Flag 'pI outside clinical range': flagged 14, 7 failed, precision 0.5, recall 0.084

Verdict
  Total score AUC is 0.522. Pareto front rank AUC is 0.574. 0.50 is random. Neither predicts good antibodies on Jain 137.
  Front 1 enrichment is 0.78x. Below 1.0 means front 1 holds fewer good antibodies than random. The Pareto front shows trade-offs, it does not find winners.
  False negative rate is 0.796: that share of good antibodies sits in 'deprioritise'. Do not drop a candidate because it is not on front 1.
  What did improve: CDR-H3 is found in 137 of 137 (was 122), the variable domain cut is exact on all 20 KEGG chains (was off by up to 7 residues), humanness is a real axis, thresholds are real percentiles, and every flag now carries a measured precision and recall. What did not improve: the ranking itself. The total score, the equal-weight total, and the Pareto front all fail to separate good from not good on Jain 137 and on Jain 2024. Use v2 to order reading and to flag risks, never to drop a candidate.
```

## DeepSP SAP_pos_CDR (HIC only)

Config: config.json version 3.1.0.
Descriptor CSVs: results/deepsp_jain137.csv and results/deepsp_jain2024.csv. SAP_pos_CDR is a HIC risk axis only. It does not predict AC-SINS or binding, and it is not part of the total score.

- Jain 137: n=137, HIC rho 0.560 (p 1.17e-12), oriented AUC 0.706, median good 28.88, median not good 34.42.
- Jain 2024: n=43, HIC rho 0.649 (p 2.49e-06), oriented AUC 0.745, median good 26.89, median not good 33.78.
