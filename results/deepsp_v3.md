# DeepSP v3: ran, validated, SAP_pos_CDR ships as a HIC risk axis only

Date: 3 December 2026. Worker: DeepSP experimenter only. No ESM-2 or IgFold work was touched. No files under src, tests, README, or any v2 benchmark file were changed. This run replaces the earlier blocked version of this file: the boss gave a plain-words go-ahead ("complete everything then send me the screenshot") to run the DeepSP code that was stopped before, so this run proceeded on that go-ahead.

## Verdict first

Ship recommendation: yes, for one descriptor only. Ship SAP_pos_CDR as a lower-is-better HIC risk axis. It beats v2 on both Jain sets: oriented AUC 0.706 on Jain 137 and 0.745 on Jain 2024, against v2 total score AUC 0.522 on Jain 137. Per-assay Spearman vs HIC is 0.560 (p 1.2e-12) on Jain 137 and 0.649 (p 2.5e-06) on Jain 2024. Both 95 percent bootstrap CIs sit above 0.522 (137: 0.612 to 0.789; 2024: 0.600 to 0.882).

Scope limit, read this before using the number: the signal is HIC only. SAP_pos_CDR has no AC-SINS signal (rho 0.064 on 137, 0.166 on 2024, neither significant), no CSI-BLI signal, and no SAS signal. Good is defined as HIC under 10 AND AC-SINS under 5, so the AUC vs good is driven by the HIC half. Ship it as one risk axis, not as a total score and not as a good/bad classifier on its own. Do not ship any SCM descriptor: the SCM_neg AC-SINS and CSI-BLI signal seen on Jain 137 did not replicate on Jain 2024. Do not ship the 3-descriptor combo: it adds nothing over SAP_pos_CDR alone on Jain 2024 (0.721 vs 0.745).

## What ran

Repo: https://github.com/Lailabcode/DeepSP.git, commit 86cd81dc22f003ff6dc0b0739f9a8c1a9727c953, MIT licence 2024 Lailabcode, paper Kalejaye et al., Computational and Structural Biotechnology Journal 23:2220-2229 (2024). Local copy at experiments/deepsp/repo.

Pipeline, same design as the repo predictor: read antibody names with heavy and light variable sequences, number each chain IMGT, build one fixed aligned string per antibody (145 heavy positions plus 127 light positions, gaps kept), one-hot encode over 21 symbols (20 amino acids plus gap), feed three Conv1D models (SAP pos, SCM neg, SCM pos), each outputting 10 values, total 30 descriptors.

Two changes from the repo script, both forced by this VM:

1. Alignment uses ANARCII 2.0.8 instead of ANARCI. ANARCI needs hmmscan (HMMER 3.3.2), which is not installed and cannot be installed here without conda. ANARCII runs on torch CPU with no HMMER dependency. The port was validated position by position before any descriptor was trusted (see validation below).
2. Inference uses TensorFlow 2.22.0 with tf_keras 2.22.0 instead of the pinned TensorFlow 2.12.0 and Keras 2.12.0 on Python 3.11.5. The pinned stack cannot install here: the VM has Python 3.12.3 only, no Python 3.11 binary, and no conda. TF 2.22 plus tf_keras loaded the Keras 2 era model files and reproduced the repo's own published descriptors (see validation below). A pure numpy reimplementation of the same three models was also built as a cross-check and agrees with TF within output rounding.

Work was split across two venvs to keep them separate and memory low. Numbering ran in the existing /home/hatch/.venvs/v2cpu (anarcii 2.0.8, torch 2.15.0+cpu, numpy 2.5.5). Inference and stats ran in the new /home/hatch/.venvs/deepsp. The v2cpu venv was not modified.

## Environment, exact versions

New venv: /home/hatch/.venvs/deepsp, Python 3.12.3. Installed: tensorflow 2.22.0, tensorflow-cpu 2.22.0, tf-keras 2.22.0, keras 3.15.1, h5py 3.14.0, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, scikit-learn 1.9.1, biopython 1.88.

Numbering venv: /home/hatch/.venvs/v2cpu, anarcii 2.0.8, torch 2.15.0+cpu, numpy 2.5.5, scipy 1.18.1 (pre-existing, untouched).

VM at run time: Python 3.12.3, 4 CPUs, 8 GB RAM, about 900 MB to 1.2 GB available, swap in use. All runs were sequential, one process at a time, threads capped at 2.

## Validation, in order, all passed

1. ANARCII port vs ANARCI ground truth. Ground truth: the repo's own ANARCI aligned CSVs (seq_aligned_H2_imgt.csv and seq_aligned_KL2_imgt.csv) for the 16 mAbs in its seq_H.fasta and seq_L.fasta. DeepSP aligned strings were built from both sources with the repo's own inclusion lists and position maps, then compared position by position. Result: 0 mismatches in 4352 positions (16 mAbs x 272 positions), both chains, all 16 mAbs. The README warns ANARCII numbering can differ slightly from ANARCI; on this validation set it does not differ at all. Script: experiments/deepsp/work/anarcii_validate.py.
2. End to end reproduction of the repo's published descriptors. The 16 repo mAbs (DeepSP_input.csv) were run through the full pipeline (ANARCII numbering plus model inference) and compared with the repo's DeepSP_descriptors_anarci2.csv (480 values). Numpy inference: max relative diff 2.0e-05, median 7.5e-07. TF/tf_keras inference: max relative diff 1.2e-05. Both are CSV rounding level.
3. TF vs numpy cross-check on every run set. Max absolute diff 0.01 across all Jain values, which is the 6 significant figure output rounding; the largest relative diffs (about 0.001) are all on near-zero values with absolute diffs under 2.4e-05. The shipped CSVs use the TF outputs, the faithful framework path; numpy agrees.
4. Therapeutics full-length check. examples/therapeutics.fasta holds full-length chains (heavy 440 to 451 aa, light 214 to 218 aa). Aligned strings from full chains vs the same chains truncated to the first 130 heavy and 115 light residues are identical on all 10 antibodies, 0 mismatches, so the constant region does not affect numbering. Non-gap counts are 113 to 121 heavy and 107 to 111 light, as expected for variable domains. As a further check, the therapeutics run reproduces the repo's descriptor row for adalimumab exactly: the repo's mAb1 is adalimumab (identical VH and VL), and the run values match its published row (SAP_pos_CDR 27.50, SAP_pos_Fv 89.33, SCM_neg_Fv 1185.11, SCM_pos_Fv 2109.09).
5. Jain joins rechecked. Jain 137 joins to 137 antibodies, 54 good under HIC under 10 and AC-SINS under 5. Jain 2024 joins to 43 antibodies, 10 good under the same rule. Overlap between the sets is 0. These counts match benchmark_v2.md.

## Runs and timings

Stage 1 numbering (v2cpu venv, script experiments/deepsp/work/number_aligned.py):

- Repo 16 mAbs: 15.9 s total, 0 chains with errors.
- Therapeutics 10: 17.7 s total, 0 chains with errors.
- Jain 137: 53.0 s total (274 chains), 0 chains with errors.
- Jain 2024: 16.6 s total (86 chains), 0 chains with errors.

Stage 2 inference, TF/tf_keras (deepsp venv, script experiments/deepsp/work/predict_deepsp.py):

- Repo 16: 22.5 s total (first model 21.6 s graph build, then 0.5 s each).
- Therapeutics 10: 8.6 s total.
- Jain 137: 10.2 s total.
- Jain 2024: 7.3 s total.

Stage 2 inference, numpy cross-check (script experiments/deepsp/work/predict_numpy.py): repo 16 in 2.2 s, therapeutics 2.3 s, Jain 137 in 5.0 s, Jain 2024 in 1.8 s.

Install time: light stack (numpy, pandas, scipy, scikit-learn, biopython) about 45 s; tensorflow-cpu plus tf-keras about 300 s. One install failure on the way: the first TF install failed with "No space left on device" because pip used the 512 MB tmpfs /tmp to unpack the wheel. Fixed by setting TMPDIR to ~/workspace/tmp-pip and passing --no-cache-dir; the temp dir was removed after. No other errors. All 30 outputs finite on all three sets. Jain 137 descriptor range: min -20.84, max 2956.56. Jain 2024: min -17.17, max 2595.13. Therapeutics: min -1.90, max 2383.97. Same ballpark as the repo example values.

Exact run commands (from the repo root ~/workspace/immunitoai-triage-ranker unless noted):

- `python3 -m venv /home/hatch/.venvs/deepsp`
- `/home/hatch/.venvs/deepsp/bin/pip install -q numpy pandas scipy scikit-learn biopython`
- `mkdir -p ~/workspace/tmp-pip && TMPDIR=~/workspace/tmp-pip /home/hatch/.venvs/deepsp/bin/pip install -q --no-cache-dir tensorflow-cpu tf-keras` (then `rm -rf ~/workspace/tmp-pip`)
- `python3 experiments/deepsp/work/build_inputs.py` (builds input_jain137.csv, input_jain2024.csv, input_therapeutics.csv from data/raw and examples/therapeutics.fasta)
- `OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 /home/hatch/.venvs/v2cpu/bin/python experiments/deepsp/work/number_aligned.py experiments/deepsp/work/input_jain137.csv experiments/deepsp/work/aligned_jain137.csv` (same pattern for input_jain2024.csv and input_therapeutics.csv, and for repo/DeepSP_input.csv)
- `OMP_NUM_THREADS=2 TF_NUM_INTRAOP_THREADS=2 TF_NUM_INTEROP_THREADS=2 /home/hatch/.venvs/deepsp/bin/python experiments/deepsp/work/predict_deepsp.py experiments/deepsp/work/aligned_jain137.csv experiments/deepsp/work/desc_jain137_tf.csv` (same pattern for the other aligned files)
- `/home/hatch/.venvs/deepsp/bin/python experiments/deepsp/work/stats_deepsp.py experiments/deepsp/work/desc_jain137_tf.csv experiments/deepsp/work/input_jain137.csv experiments/deepsp/work/desc_jain2024_tf.csv experiments/deepsp/work/input_jain2024.csv`

Stats method: Spearman rho and p from scipy.stats.spearmanr; AUC from sklearn roc_auc_score. Orientation rule, fixed before seeing Jain 2024: for each descriptor, the direction is set on Jain 137 (flip if its raw AUC vs good is under 0.5), then the same oriented AUC is computed on Jain 2024. Raw AUCs are reported too, so the flip is visible. The 3-descriptor combo was also fixed on Jain 137 only: sum of z-scores of the top 3 descriptors by absolute Spearman vs HIC on Jain 137 (SAP_pos_CDR, SAP_pos_Fv, SAP_pos_CDRH3), each oriented so higher means lower HIC on Jain 137. Bootstrap CIs are 2000 resamples, seed 7.

## Numbers

Good = HIC under 10 and AC-SINS under 5. Jain 137: n 137, good 54. Jain 2024: n 43, good 10. Direction note: SAP_pos descriptors correlate positively with HIC, so higher SAP_pos means worse HIC. Raw AUC vs good is therefore under 0.5 (0.294 for SAP_pos_CDR on 137); oriented AUC flips it to 0.706. Orientation is set on Jain 137 and carried to Jain 2024 unchanged.

Best descriptors (oriented AUC on both sets, HIC rho on both sets):

| descriptor | rho HIC 137 (p) | rho HIC 2024 (p) | AUC 137 oriented | AUC 2024 oriented |
|---|---:|---:|---:|---:|
| SAP_pos_CDR | 0.560 (1.2e-12) | 0.649 (2.5e-06) | 0.706 | 0.745 |
| SAP_pos_CDRH3 | 0.407 (7.8e-07) | 0.522 (3.3e-04) | 0.707 | 0.745 |
| SAP_pos_Fv | 0.452 (2.9e-08) | 0.425 (0.0045) | 0.673 | 0.615 |
| SAP_pos_Hv | 0.312 (2.1e-04) | 0.522 (3.3e-04) | 0.596 | 0.627 |
| SAP_pos_CDRH2 | 0.235 (0.0056) | 0.444 (0.0029) | 0.543 | 0.548 |

Combo (SAP_pos_CDR + SAP_pos_Fv + SAP_pos_CDRH3, fixed on 137): AUC 0.719 on 137 and 0.721 on 2024; rho vs HIC -0.543 (p 7.1e-12) on 137 and -0.589 (p 3.2e-05) on 2024 (negative because the combo is oriented so higher means lower HIC). It does not beat SAP_pos_CDR alone on 2024, so it is not the recommendation.

Bootstrap 95 percent CIs (2000 resamples, seed 7): SAP_pos_CDR 0.706 [0.612, 0.789] on 137 and 0.745 [0.600, 0.882] on 2024. SAP_pos_CDRH3 0.707 [0.615, 0.793] and 0.745 [0.586, 0.882]. Combo 0.719 [0.631, 0.803] and 0.721 [0.554, 0.864]. SAP_pos_Fv 2024 CI [0.429, 0.803] crosses 0.5, so Fv alone is weaker evidence than CDR.

Multiple testing: 30 descriptors were tested. The SAP_pos_CDR HIC p values (1.2e-12 on 137, 2.5e-06 on 2024) survive Bonferroni correction for 150 tests (threshold 3.3e-04) on both sets. The replication on the independent Jain 2024 set is the stronger evidence, not the p value alone.

Full per-descriptor table. Columns: rho and p vs each assay on Jain 137, oriented AUC on 137, rho and p vs HIC and AC-SINS on Jain 2024 (2024 has only those two assays), oriented AUC on 2024. Rows sorted by absolute rho vs HIC on 137.

| descriptor | rho HIC 137 | p | rho ACSINS 137 | p | rho CSIBLI 137 | p | rho SAS 137 | p | rho SGACSINS 137 | p | AUC137o | rho HIC 2024 | p | rho ACSINS 2024 | p | AUC2024o |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SAP_pos_CDR | 0.560 | 1.2e-12 | 0.064 | 0.46 | 0.044 | 0.61 | 0.092 | 0.28 | -0.374 | 6.6e-06 | 0.706 | 0.649 | 2.5e-06 | 0.166 | 0.29 | 0.745 |
| SAP_pos_Fv | 0.452 | 2.9e-08 | 0.036 | 0.67 | 0.072 | 0.40 | 0.126 | 0.14 | -0.277 | 0.0011 | 0.673 | 0.425 | 0.0045 | 0.107 | 0.49 | 0.615 |
| SAP_pos_CDRH3 | 0.407 | 7.8e-07 | 0.089 | 0.30 | 0.006 | 0.95 | -0.021 | 0.81 | -0.257 | 0.0024 | 0.707 | 0.522 | 3.3e-04 | 0.110 | 0.48 | 0.745 |
| SAP_pos_Hv | 0.312 | 2.1e-04 | 0.012 | 0.89 | -0.022 | 0.80 | 0.027 | 0.75 | -0.211 | 0.013 | 0.596 | 0.522 | 3.3e-04 | 0.153 | 0.33 | 0.627 |
| SAP_pos_Lv | 0.278 | 0.0010 | 0.111 | 0.20 | 0.147 | 0.086 | 0.091 | 0.29 | -0.240 | 0.0047 | 0.618 | -0.089 | 0.57 | -0.036 | 0.82 | 0.494 |
| SAP_pos_CDRH2 | 0.235 | 0.0056 | 0.116 | 0.18 | 0.003 | 0.97 | 0.060 | 0.49 | -0.217 | 0.011 | 0.543 | 0.444 | 0.0029 | 0.100 | 0.52 | 0.548 |
| SCM_pos_CDR | -0.211 | 0.013 | 0.291 | 5.7e-04 | 0.344 | 3.8e-05 | 0.113 | 0.19 | 0.057 | 0.51 | 0.522 | -0.030 | 0.85 | 0.021 | 0.90 | 0.585 |
| SCM_neg_CDRH3 | 0.187 | 0.029 | -0.141 | 0.099 | -0.151 | 0.078 | 0.006 | 0.94 | -0.026 | 0.76 | 0.539 | -0.087 | 0.58 | -0.214 | 0.17 | 0.388 |
| SCM_pos_CDRH1 | -0.182 | 0.033 | 0.281 | 8.9e-04 | 0.239 | 0.0049 | -0.027 | 0.76 | -0.022 | 0.80 | 0.509 | -0.378 | 0.012 | -0.135 | 0.39 | 0.597 |
| SCM_pos_Hv | -0.181 | 0.034 | 0.267 | 0.0016 | 0.174 | 0.042 | 0.010 | 0.91 | 0.022 | 0.80 | 0.519 | -0.010 | 0.95 | 0.201 | 0.20 | 0.270 |
| SCM_pos_Fv | -0.181 | 0.034 | 0.222 | 0.0091 | 0.220 | 0.0097 | 0.047 | 0.59 | 0.072 | 0.40 | 0.526 | -0.066 | 0.68 | 0.065 | 0.68 | 0.355 |
| SCM_pos_CDRH2 | -0.174 | 0.042 | 0.336 | 6.0e-05 | 0.280 | 9.3e-04 | 0.076 | 0.38 | -0.045 | 0.60 | 0.513 | -0.115 | 0.46 | 0.126 | 0.42 | 0.642 |
| SCM_neg_Hv | 0.153 | 0.075 | -0.351 | 2.6e-05 | -0.283 | 8.0e-04 | 0.005 | 0.96 | 0.069 | 0.43 | 0.518 | 0.114 | 0.47 | -0.171 | 0.27 | 0.642 |
| SCM_neg_Fv | 0.149 | 0.083 | -0.363 | 1.3e-05 | -0.368 | 9.5e-06 | 0.005 | 0.95 | 0.059 | 0.49 | 0.519 | 0.050 | 0.75 | 0.003 | 0.99 | 0.500 |
| SCM_pos_Lv | -0.148 | 0.084 | 0.057 | 0.51 | 0.169 | 0.049 | 0.064 | 0.43 | 0.106 | 0.22 | 0.522 | -0.110 | 0.48 | -0.231 | 0.14 | 0.621 |
| SCM_neg_CDR | 0.126 | 0.14 | -0.350 | 2.8e-05 | -0.362 | 1.4e-05 | 0.001 | 0.99 | 0.070 | 0.42 | 0.524 | 0.006 | 0.97 | -0.017 | 0.91 | 0.485 |
| SCM_pos_CDRH3 | -0.112 | 0.19 | 0.117 | 0.17 | 0.138 | 0.11 | 0.008 | 0.92 | 0.073 | 0.40 | 0.504 | 0.027 | 0.86 | 0.052 | 0.74 | 0.555 |
| SCM_neg_CDRH2 | 0.107 | 0.21 | -0.345 | 3.7e-05 | -0.322 | 1.2e-04 | 0.033 | 0.70 | 0.064 | 0.46 | 0.531 | 0.206 | 0.18 | -0.113 | 0.47 | 0.642 |
| SCM_neg_Lv | 0.099 | 0.25 | -0.202 | 0.018 | -0.319 | 1.5e-04 | -0.033 | 0.70 | 0.005 | 0.96 | 0.537 | -0.016 | 0.92 | 0.202 | 0.19 | 0.397 |
| SCM_pos_CDRL1 | -0.094 | 0.27 | 0.078 | 0.37 | 0.179 | 0.036 | 0.020 | 0.82 | 0.072 | 0.40 | 0.509 | 0.109 | 0.48 | 0.120 | 0.44 | 0.548 |
| SCM_neg_CDRL3 | 0.090 | 0.30 | -0.293 | 5.1e-04 | -0.302 | 3.3e-04 | -0.103 | 0.23 | 0.026 | 0.76 | 0.534 | -0.234 | 0.13 | 0.046 | 0.77 | 0.536 |
| SAP_pos_CDRL3 | 0.076 | 0.38 | 0.017 | 0.85 | 0.124 | 0.15 | 0.119 | 0.17 | -0.087 | 0.31 | 0.528 | -0.075 | 0.63 | -0.196 | 0.21 | 0.591 |
| SCM_neg_CDRL1 | 0.072 | 0.40 | -0.222 | 0.0092 | -0.278 | 9.9e-04 | -0.015 | 0.87 | 0.046 | 0.60 | 0.566 | -0.067 | 0.67 | 0.201 | 0.20 | 0.397 |
| SAP_pos_CDRH1 | 0.069 | 0.43 | 0.060 | 0.49 | 0.078 | 0.36 | 0.077 | 0.37 | -0.108 | 0.21 | 0.521 | -0.147 | 0.35 | 0.094 | 0.55 | 0.518 |
| SCM_pos_CDRL3 | -0.055 | 0.53 | 0.194 | 0.023 | 0.226 | 0.0078 | 0.079 | 0.36 | 0.001 | 0.99 | 0.501 | 0.186 | 0.23 | -0.067 | 0.67 | 0.533 |
| SCM_neg_CDRL2 | 0.054 | 0.53 | -0.121 | 0.16 | -0.238 | 0.0051 | -0.105 | 0.22 | -0.016 | 0.86 | 0.548 | 0.033 | 0.83 | 0.135 | 0.39 | 0.452 |
| SCM_pos_CDRL2 | -0.052 | 0.55 | 0.145 | 0.092 | 0.214 | 0.012 | 0.225 | 0.0082 | 0.027 | 0.75 | 0.567 | -0.123 | 0.43 | -0.086 | 0.58 | 0.476 |
| SCM_neg_CDRH1 | 0.048 | 0.58 | -0.342 | 4.3e-05 | -0.231 | 0.0066 | 0.069 | 0.42 | 0.154 | 0.073 | 0.545 | 0.421 | 0.0050 | 0.206 | 0.19 | 0.348 |
| SAP_pos_CDRL1 | 0.044 | 0.61 | -0.082 | 0.34 | -0.078 | 0.37 | -0.066 | 0.44 | 0.037 | 0.67 | 0.506 | 0.158 | 0.31 | 0.382 | 0.011 | 0.730 |
| SAP_pos_CDRL2 | -0.019 | 0.83 | -0.073 | 0.40 | -0.031 | 0.72 | 0.023 | 0.79 | 0.015 | 0.86 | 0.550 | 0.061 | 0.70 | 0.061 | 0.70 | 0.509 |

Reading notes:

- SAP_pos is the only family with a replicating signal, and it is HIC only. SAP_pos_CDR also tracks SGAC-SINS in the expected direction (rho -0.374, p 6.6e-06 on 137; SGAC-SINS is higher-is-better, so higher SAP means lower SGAC-SINS, i.e. worse). On Jain 2024 there is no SGAC-SINS assay to check.
- SCM_neg looked interesting on Jain 137 for AC-SINS and CSI-BLI (for example SCM_neg_Fv rho -0.363, p 1.3e-05 vs AC-SINS and -0.368, p 9.5e-06 vs CSI-BLI), but on Jain 2024 the same descriptors give rho 0.003 and 0.050 vs AC-SINS. That is a failed replication, so no SCM descriptor ships. SCM_pos_CDR shows the same pattern (137: rho 0.291 vs AC-SINS, 0.344 vs CSI-BLI; 2024: -0.030 and 0.021).
- SAP_pos_Lv replicates on neither HIC nor AUC on 2024 (AUC 0.494) despite a 137 AUC of 0.618. SAP_pos_CDRL1 has a 2024 AUC of 0.730 but a 137 AUC of 0.506 and no HIC signal on 137 (rho 0.044); that is a small-sample artefact on 10 good antibodies, not a ship case.
- SAP_pos_CDR median on Jain 137: good 28.88, not good 34.42. Jain 137 SAP_pos_CDR range: 16.11 to 52.19. Therapeutics SAP_pos_CDR values: nivolumab 18.78 (lowest), adalimumab 27.50, cemiplimab 27.32, durvalumab 32.17, ipilimumab 33.24, avelumab 33.63, cetuximab 34.88, pembrolizumab 36.01, trastuzumab 37.20, atezolizumab 38.11 (highest). For reference, the repo example mAb values sit in the same range.

## Ship rule applied

Rule: recommend shipping only if a descriptor, or a simple combination fixed before seeing Jain 2024, beats v2 on both sets. v2 baseline: total score AUC 0.522 on Jain 137, per-assay Spearman near zero, Pareto front 1 enrichment 0.78x.

- SAP_pos_CDR: oriented AUC 0.706 (137) and 0.745 (2024), both above 0.522; HIC rho 0.560 and 0.649, far from near zero. Passes.
- SAP_pos_CDRH3: 0.707 and 0.745. Passes, and is nearly identical to CDR (CDR is dominated by CDRH3 here); CDR is the recommended single axis because it is the aggregate the paper defines.
- 3-descriptor combo: 0.719 and 0.721. Passes numerically but adds nothing over SAP_pos_CDR alone on 2024, so not recommended.
- No SCM descriptor passes on both sets. No other SAP descriptor passes with a replicating per-assay signal.

Ship recommendation: yes, SAP_pos_CDR only, as a lower-is-better HIC risk axis. It does not replace the v2 total score, it adds one axis that v2 lacked: v2 per-assay HIC Spearman was near zero, and its best HIC axis (hic_charge_risk, rho 0.295) is well below SAP_pos_CDR at 0.560. AC-SINS remains uncovered by DeepSP; nothing in this run fixes that.

No binding prediction claim is made. These are retrospective correlations on 137 plus 43 antibodies. The 2024 set has only 10 good antibodies, so its AUC CIs are wide. The axis should be presented as a measured HIC risk signal, not as a developability verdict.

## Files

- This report: results/deepsp_v3.md
- Machine readable summary: results/deepsp_v3.json (all 30 descriptors, versions, timings, ship recommendation)
- Descriptor CSVs (TF outputs, Name plus heavy and light chains plus 30 descriptors): results/deepsp_jain137.csv (137 rows), results/deepsp_jain2024.csv (43 rows)
- Working scripts and intermediates (not deliverables): experiments/deepsp/work/ (anarcii_validate.py, number_aligned.py, predict_deepsp.py, predict_numpy.py, stats_deepsp.py, build_inputs.py, aligned_*.csv, desc_*.csv, stats_out.json)
- Nothing under src, tests, README, experiments_v3.md, or benchmark_v3.md was edited. The parent agent synthesizes.
