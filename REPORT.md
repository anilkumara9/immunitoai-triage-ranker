# Antibody Triage Ranker: Full Project Report

Version: triage 3.1.0 (ranker 2.0.0). Date: 7 December 2026. Author: Meda Anil Kumar, Computer Science Engineering, GitHub: anilkumara9. Tests: 65 pass, last rerun `python3 -m unittest discover -s tests`, 65 tests in 16.5 seconds, OK.

Every number in this report comes from a benchmark file in this repo. The source file is cited beside each table and, where a number is used in text, in the sentence that introduces it. No number was invented. No private ImmunitoAI data was used.

## 1. Executive summary

ImmunitoAI designs 1,000 to 10,000 antibodies per target with its platform AbInitio. Making a few takes about a week. Making a large library takes 6 to 8 weeks. The bottleneck is choosing which designs to make first, not generating more designs. This project built a command line tool, the Antibody Triage Ranker, that takes heavy and light chain sequences and returns a ranked list with a clear flag for each risk. It ranks by developability, not by binding. It does not predict binding anywhere.

The honest result, from results/benchmark_v2.md and results/benchmark_v3.md:

- The v2 total score does not predict lab assays. AUC 0.522 on Jain 137, where 0.50 is random. Pareto front 1 enrichment 0.78x, below random. False negative rate 0.796.
- One signal ships: DeepSP SAP_pos_CDR, as a HIC risk axis only. Oriented AUC 0.706 on Jain 137 and 0.745 on Jain 2024. HIC rho 0.560 on Jain 137 (p 1.2e-12) and 0.649 on Jain 2024 (p 2.5e-06). No AC-SINS signal.
- Two ESM-2 signals do not ship. t6 AUC 0.629 on Jain 137 and 0.361 on Jain 2024. t12 AUC 0.580 on Jain 137 and 0.439 on Jain 2024. Both fail the both sets ship rule.
- IgFold did not run. Blocked twice by execution risk checks before install. No numbers exist, none are claimed.

The tool is usable now for one job: order reading and flag risks. It must never be used to drop a candidate on score alone. The test that matters is one only ImmunitoAI can run: 100 past designs with known lab outcomes, run blind, scored with the feedback command in this repo.

## 2. Background on ImmunitoAI

Source for this section: CEO_BRIEF_v3.md and the research in RESEARCH.md, which cite immunitoai.com, YourStory, Founder Thesis, Tracxn, and Inc42, all retrieved 3 December 2026.

ImmunitoAI, legally Immunitoai Private Limited, Bengaluru, incorporated 28 November 2020, is an AI native therapeutics company, not a SaaS, hospital app, or diagnostic. Founders: Dr Aridni Shah, CEO, PhD biological sciences NCBS-TIFR; Trisha Chatterjee, CTO, MSc computer science Delhi, previously senior SDE R and D at GreyOrange, about 10 years robotics and ML. Dr Abhishek Mathur is CSO.

Origin: Shah's honeybee PhD. No commercial antibody existed for honeybee proteins, custom work took a year to a year and a half with no guarantee. Platform AbInitio is a family of in-house deep learning models that designs novel antibodies de novo from target 3D structure alone, with no pre-existing antibody and no animal source. Atomic coordinates are turned into graphs, models learn epitope paratope structural complementarity, and a diffusion model is cited in the Founder Thesis profile. The biology team locks disease, target, epitope, and agonism or antagonism before design. Drug properties (stability, affinity, specificity, developability) are screened at design, then its own wet lab tests binding, specificity, and function. Failures feed back into a proprietary dataset.

The old method it replaces: animal immunisation 3 months to 1.5 years, screening 10 million to a billion sequences down to 10 to 20 leads, many failing developability. Company claim, not independently proven: cuts 4 to 5 year discovery to 11 to 12 months. It designs 1,000 to 10,000 candidates per target for lab testing. Synthesis takes about a week for a few sequences, 6 to 8 weeks for a large library.

Pipeline: preclinical only, no human trials, no candidate names publicly disclosed. Public targets CD40, GITR, CXCR4. Disease areas oncology, autoimmune, haematology, neurology, and fibrosis. Founder Thesis said 4 in-house targets in cancer and autoimmune in lab validation. Cell based assay functional data claimed by the company. Animal data is the stated next milestone.

Business model: the platform is not rented out. Own assets to development candidate, then out-licensing, plus co-discovery (partner target) and co-development to preclinical. Partner gets a validated candidate, not model access. Buyer takes IP and trial costs. Founder cited typical preclinical deals as triple digit millions total, 10 to 50 million dollars upfront plus milestones and royalties.

Funding: pre-seed March 2021 55,000 dollars Entrepreneur First; seed September 2021 1 million dollars led by pi Ventures; Series A announced 25 November 2025 6.1 million dollars, about 52 to 54 crore rupees, led by Ashish Kacholia (about 3 million dollars, pi Ventures 1.25 million dollars, Anicut Capital 1 million dollars, plus 3one4 Capital, AC Ventures, JITO, LVX, JJ Family, angels). Total about 7.1 million dollars in press and Inc42, Tracxn showed 7.98 million dollars over 6 rounds including small extensions. Team about 25 people (Inc42 said 19). FY25 revenue 5.8 lakh rupees, down from 44.9 lakh rupees FY24, effectively pre-revenue.

## 3. Problem and why triage

The problem was chosen because it is the bottleneck ImmunitoAI named itself, not the flashy part. AbInitio already generates thousands of designs. The hard part starts after design: which of 1,000 to 10,000 designs are worth synthesising first, when each round costs weeks and money, and when the goal is to test very few candidates after the platform improves. A binder is not a drug. A design can bind and still clump, fall apart, or carry weak chemical points that show up late.

Rejected, and why:

- A clone of AbInitio. They already have it. Rebuilding it would add nothing.
- A website demo. A demo gives a lab nothing it can use on real sequences.
- A chatbot. Same reason: no use on a real design list.
- A sequence only binding predictor. They would spot a fake binding claim immediately, and binding is their core work, not a side tool.

Chosen: Antibody Triage Ranker. It takes heavy and light chain sequences and returns a ranked list with a triage action and a one line reason, scoring whether a design looks makeable as a drug, not whether it binds. The pitch line for the CEO, from CEO_BRIEF_v3.md: built on public data, here is the honest benchmark, test it blind on 100 of your past designs and report what it got wrong. No job ask is made in the brief.

## 4. Methods

### 4.1 Data and definitions

Source: results/benchmark_v2.md, data/SOURCES.md, data/manifest.json.

- Jain et al. 2017: 137 clinical antibodies, five measured assays: HIC, AC-SINS, CSI-BLI, SAS, SGAC-SINS. Good was defined before scoring as HIC under 10 minutes and AC-SINS under 5 nm. 54 good out of 137 (39.4 percent).
- Jain 2024 assessment: 43 antibodies, HIC and AC-SINS, zero sequence overlap with Jain 137, held out by study. 10 good out of 43 (23.3 percent).
- KEGG Drug: 10 approved antibodies in examples/therapeutics.fasta, full heavy and light chains.
- Thera-SAbDab: 1,133 therapeutics in data/reference, 150 used for the humanness sample in the benchmark.
- IMGT human germline V genes: 129 genes, 55 IGHV, 41 IGKV, 33 IGLV, functional *01 alleles only.
- Ship rule, fixed before v3 experiments: a new signal ships only if it beats v2 on both Jain 137 and Jain 2024, with no weights fitted after seeing test data.
- AUC: area under the receiver operating characteristic curve against good, where 0.50 is random. DeepSP oriented AUC flips the direction fixed on Jain 137, so higher oriented AUC means better separation of good from not good. Spearman rho: rank correlation against an assay value, with p value from scipy.

### 4.2 v1: weighted total score

Source: results/benchmark.md, AUDIT.md, README.md.

Python CLI, standard library plus scipy for the benchmark. Metrics: aggregation hydrophobic windows, solubility proxy, chemical liabilities (NG, DG, M oxidation and others), net charge and pI, CDR-H3 length. Weights fixed and shown: aggregation 30, solubility 25, liabilities 20, charge 15, CDR-H3 10. Output was pass, warn, reject. On the 10 KEGG examples: 8 pass, 2 warn, top pembrolizumab 90, durvalumab 88, atezolizumab 87, trastuzumab 86, warns cemiplimab 62, cetuximab 61.

Audit, in AUDIT.md, found 17 flaws, including liabilities counted on full length chains, which punished every approved drug, and charge counted three times. Those were fixed in v2. The v1 benchmark, from results/benchmark.md: top 10 percent held 7 of 13 good, enrichment 1.37x, mean score good 82.4 vs not good 80.5, total score Spearman near zero and non-significant on all assays (HIC 0.010, AC-SINS 0.032, CSI-BLI 0.076, SAS -0.042, SGAC-SINS 0.066).

### 4.3 v2: modular platform, Pareto fronts, flags

Source: results/benchmark_v2.md, results/experiments_v2.md, RESEARCH.md.

v2 rebuilt the tool as a modular platform in src/v2, with one module per metric and a common run interface, a registry, Pareto ranking, hard flags, humanness, a lab feedback module, and candidate cards. Changes that were measured:

- CDR-H3 finder: missed 15 of 137 in v1 (10.9 percent), misses 0 of 137 in v2. Validated against ANARCII 2.0.8: CDR-H3 agreement 137 of 137 Jain, 10 of 10 KEGG.
- Variable domain cut: fixed 120/107 in v1, error up to 7 residues. Framework 4 motif cut in v2 is exact on all 20 KEGG chains, error 0, fallback used 0 of 20.
- Charge counted once in v2, shown as two axes, because it is a trade off: Fv charge vs HIC rho -0.291 to -0.343 and vs AC-SINS rho +0.211 to +0.325 in different analyses. It helps one assay and hurts the other.
- Humanness added as a real axis: identity to 129 IMGT human germline V genes. Jain median 84.9 percent, Thera-SAbDab median 89.1 percent, cetuximab (chimeric) 61.5 percent, lowest of the 10 KEGG examples.
- Thresholds are real computed Jain percentiles, recomputed each benchmark run. The false v1 claim of 5th to 95th percentile thresholds was removed.
- Flags now carry measured precision and recall, for example Met in CDR-H3 precision 0.667 recall 0.289, hot windows over 8 precision 1.0 recall 0.048.
- Weight sensitivity: equal weights vs current weights rank rho 0.954, top 13 overlap 10 of 13. Weights barely matter, as the audit said.

The Pareto sort uses three axes: agg_hot_windows, liabilities_total, and acsins_charge_risk. All seven axes put 123 of 137 on front 1. Four axes put 104 on front 1. Three put 13 on front 1. The total score is kept only as a secondary sort inside a front.

The unified interface, triage 3.1.0, is in src/cli.py: rank, benchmark, feedback, cards, targets. Config lives in one file, config.json, loaded by src/config.py. Weights, flag cuts, reference percentiles, the 50 MB cap, and file paths all come from it, and the benchmark records the config version.

### 4.4 v3: DeepSP

Source: results/deepsp_v3.md, results/deepsp_v3.json, results/benchmark_v3.md.

Repo: github.com/Lailabcode/DeepSP, commit 86cd81dc22f003ff6dc0b0739f9a8c1a9727c953, MIT licence, paper Kalejaye et al., Computational and Structural Biotechnology Journal 23:2220-2229 (2024). Separate venv /home/hatch/.venvs/deepsp, TensorFlow 2.22.0 CPU, tf-keras 2.22.0, ANARCII 2.0.8. ANARCII port validated with 0 mismatches in 4,352 positions vs repo ANARCI alignments. Repo published descriptors reproduced to max relative diff 1.2e-05. One install failure was pip running out of space on the 512 MB tmpfs /tmp, fixed with TMPDIR on big disk. About 45 minutes wall clock including install.

Pipeline: read antibody names with heavy and light variable sequences, number each chain IMGT, build one fixed aligned string per antibody (145 heavy positions plus 127 light positions, gaps kept), one hot encode over 21 symbols, feed three Conv1D models (SAP pos, SCM neg, SCM pos), each outputting 10 values, total 30 descriptors. Stats method: Spearman rho and p from scipy, AUC from sklearn, orientation fixed on Jain 137 and carried to Jain 2024 unchanged, bootstrap CIs 2000 resamples, seed 7.

Integration: src/v2/metrics/deepsp.py reads a supplied descriptor value, so the ranker itself stays free of TensorFlow. The flag fires over 34.42, the Jain 137 median for not good antibodies. The value is never part of the total score.

### 4.5 v3: ESM-2 t6 and t12

Source: results/benchmark_v3.md, results/esm2_analysis.json, results/esm2_t12_analysis.json, experiments/esm2_pll.py, experiments/esm2_analyse.py.

Method, same for both models: mean per-residue pseudo-log-likelihood of VH, one masked position at a time, CPU only. t6 model: esm2_t6_8M_UR50D. t12 model: esm2_t12_35M_UR50D. Scripts gained, for t12, --out-prefix, --chunk-size 32, and --resume, so a restart does not lose finished chunks. The PLL math itself is unchanged.

- t6: Jain 137 in 1632.5 seconds, Jain 2024 in 522.4 seconds, about 12 seconds per sequence. About 33 hours for 10,000 designs at that speed.
- t12: about 2 hours 13 minutes for both sets, about 44 seconds per sequence. Jain 137 finished 06:30 UTC, Jain 2024 finished 06:57 UTC on 4 December 2026. A runtime restart at about 05:22 UTC killed the first process mid-chunk. The finished first chunk of 32 sequences was already saved, and the run resumed with --resume, so no finished work was lost. At this speed, screening 10,000 designs would take about 5 days on this machine.

### 4.6 IgFold: not run

Source: results/igfold_v3.md, results/igfold_v3.json.

IgFold was not run, installed, imported, built, or tested. Both attempts were stopped by an execution risk check on the cloned code, including the second attempt after a general go-ahead to complete everything. Nothing was installed or run, no numbers exist, none are claimed. Licence checked by plain reading: JHU Academic Software License Agreement, non-commercial use only, commercial use needs a separate written licence from Johns Hopkins Tech Ventures. Planned metric, for a future run with a fresh go-ahead naming IgFold specifically: surface hydrophobic patch area from predicted coordinates, checked for correlation on both Jain sets, shipped only if it beats v2 on both and changes the shortlist explainably.

## 5. Results

### 5.1 v2 benchmark

Source: results/benchmark_v2.md.

Table 1. v2 total score, Jain 137, n 137, good 54 (39.4 percent).

| Assay | Spearman rho, total score | p | Direction that is good |
| --- | --- | --- | --- |
| HIC | 0.027 | 0.758 | Negative |
| AC-SINS | 0.016 | 0.853 | Negative |
| CSI-BLI | 0.058 | 0.504 | Negative |
| SAS | -0.024 | 0.783 | Negative |
| SGAC-SINS | 0.061 | 0.477 | Positive |

AUC total score vs good: 0.522. AUC equal weight total vs good: 0.534. AUC Pareto front rank vs good: 0.574. None of the per-assay correlations is significant.

Table 2. Top set and front, Jain 137.

| Set | n | Good | Rate | Enrichment | Binomial p |
| --- | --- | --- | --- | --- | --- |
| Top 10 percent by total | 13 | 7 | 53.8 percent | 1.37x | 0.216 |
| Pareto front 1 | 13 | 4 | 30.8 percent | 0.78x | 0.820 |

Table 3. Triage actions, Jain 137, good rate per action.

| Action | n | Good | Good rate |
| --- | --- | --- | --- |
| Make first | 9 | 3 | 33.3 percent |
| Review flags first | 4 | 1 | 25.0 percent |
| Later | 30 | 7 | 23.3 percent |
| Deprioritise | 94 | 43 | 45.7 percent |

False negative rate: 0.796. Good antibodies in front 1: 4 of 54.

Table 4. Jain 2024, n 43, good 10 (23.3 percent), overlap with Jain 137: 0.

| Measure | Value |
| --- | --- |
| Total score vs HIC, rho | -0.116, p 0.458 |
| Total score vs AC-SINS, rho | 0.322, p 0.036 |
| Top 10 percent by total | n 4, 0 good, enrichment 0.00x |
| Front 1 | n 7, 0 good (0.0 percent) |

Table 5. Per-axis Spearman, Jain 137, from results/benchmark_v2.md. Axes are lower is better except humanness, stored negated.

| Axis | HIC | AC-SINS | CSI-BLI | SAS | SGAC-SINS |
| --- | --- | --- | --- | --- | --- |
| agg_hot_windows | 0.107 (p 0.214) | -0.173 (p 0.043) | -0.186 (p 0.029) | 0.096 (p 0.263) | -0.053 (p 0.536) |
| mean_kd | 0.148 (p 0.083) | -0.013 (p 0.878) | -0.002 (p 0.980) | -0.049 (p 0.568) | -0.106 (p 0.216) |
| liabilities_total | -0.163 (p 0.058) | 0.004 (p 0.967) | 0.003 (p 0.976) | -0.144 (p 0.092) | 0.073 (p 0.398) |
| acsins_charge_risk | -0.343 (p 4.0e-05) | 0.211 (p 0.014) | 0.213 (p 0.013) | -0.036 (p 0.674) | 0.058 (p 0.497) |
| hic_charge_risk | 0.295 (p 0.0005) | -0.324 (p 0.0001) | -0.303 (p 0.0003) | 0.022 (p 0.797) | -0.074 (p 0.389) |
| cdr_h3_len_risk | 0.195 (p 0.023) | 0.126 (p 0.141) | 0.021 (p 0.806) | 0.053 (p 0.538) | -0.071 (p 0.407) |
| humanness | -0.080 (p 0.355) | -0.129 (p 0.133) | -0.187 (p 0.029) | -0.059 (p 0.494) | 0.068 (p 0.427) |

The one real signal in v2 is charge, and it is a trade off, not a predictor. Absolute charge helps HIC and hurts AC-SINS.

Table 6. Flag precision and recall, Jain 137, good is pass, not good is fail. Source: results/benchmark_v2.md.

| Flag | Flagged | Failed among flagged | Precision | Recall |
| --- | --- | --- | --- | --- |
| Many aggregation hotspots | 4 | 4 | 1.000 | 0.048 |
| Many chemical liabilities | 2 | 2 | 1.000 | 0.024 |
| CDR-H3 length outlier | 12 | 9 | 0.750 | 0.108 |
| High mean hydrophobicity | 8 | 6 | 0.750 | 0.072 |
| Net charge outside clinical range | 13 | 9 | 0.692 | 0.108 |
| Methionine in CDR-H3 | 36 | 24 | 0.667 | 0.289 |
| pI outside clinical range | 14 | 7 | 0.500 | 0.084 |

Front 1 holds 13 candidates, 9 real failures. Real passes deprioritised: 43.

Humanness, from results/benchmark_v2.md: Jain 137 median 84.9 percent, p5 63.8, p95 97.1. Thera-SAbDab sample n 150 median 89.1 percent, p5 60.7, p95 97.5.

Similarity groups at 90 percent VH identity: 135 groups from 137 antibodies. Almost every antibody is its own group, so this split is close to a random split and proves nothing. Group half A n 69, HIC Spearman rho -0.101. Group half B n 68, HIC Spearman rho 0.170.

### 5.2 DeepSP

Source: results/deepsp_v3.md, results/deepsp_v3.json, results/benchmark_v3.md, results/benchmark_v2.md DeepSP section.

Table 7. SAP_pos_CDR, the only descriptor that ships.

| Measure | Jain 137 | Jain 2024 |
| --- | --- | --- |
| n, good | 137, 54 | 43, 10 |
| HIC rho | 0.560, p 1.2e-12 | 0.649, p 2.5e-06 |
| AC-SINS rho | 0.064, p 0.458, not significant | 0.166, p 0.287, not significant |
| Oriented AUC vs good | 0.706, 95 percent CI 0.612 to 0.789 | 0.745, 95 percent CI 0.600 to 0.882 |
| Median SAP_pos_CDR, good | 28.88 | See note below |
| Median SAP_pos_CDR, not good | 34.42 | See note below |

Note on Jain 2024 medians: results/benchmark_v2.md DeepSP section, written by the benchmark rerun, gives median good 26.89 and median not good 33.78 for Jain 2024. Those values are not repeated in results/deepsp_v3.md, which reports only Jain 137 medians. The Excel workbook does not state Jain 2024 medians, to avoid carrying a value that is not in the DeepSP report itself. The SAP values for every antibody are in results/deepsp_jain137.csv and results/deepsp_jain2024.csv, and in the Excel DeepSP_Jain sheet, so any reader can recompute them.

SAP_pos_CDR also tracks SGAC-SINS in the expected direction on Jain 137: rho -0.374, p 6.6e-06. SGAC-SINS is higher is better, so higher SAP means lower SGAC-SINS, which is worse. There is no SGAC-SINS assay on Jain 2024 to check.

Table 8. Other DeepSP descriptors that were checked and did not ship. Source: results/deepsp_v3.md.

| Descriptor | HIC rho 137 | HIC rho 2024 | Oriented AUC 137 | Oriented AUC 2024 | Why it does not ship |
| --- | --- | --- | --- | --- | --- |
| SAP_pos_CDRH3 | 0.407, p 7.8e-07 | 0.522, p 3.3e-04 | 0.707 | 0.745 | Passes numerically, nearly identical to CDR. CDR is the recommended single axis because it is the aggregate the paper defines. |
| SAP_pos_Fv | 0.452, p 2.9e-08 | 0.425, p 0.0045 | 0.673 | 0.615 | Weaker on 2024, CI crosses 0.5. |
| 3 descriptor combo, SAP_pos_CDR plus SAP_pos_Fv plus SAP_pos_CDRH3 | -0.543, p 7.1e-12 | -0.589, p 3.2e-05 | 0.719 | 0.721 | Adds nothing over SAP_pos_CDR alone on 2024 (0.721 vs 0.745). |
| SCM_neg_Fv | HIC rho 0.149, p 0.083; AC-SINS rho -0.363, p 1.3e-05 | AC-SINS rho 0.003, p 0.986 | 0.519 | 0.500 | AC-SINS signal on 137 did not replicate on 2024. |
| SCM_neg_CDR | AC-SINS rho -0.350, p 2.8e-05 | AC-SINS rho -0.017, p 0.914 | 0.524 | 0.485 | Same failed replication. |

Multiple testing: 30 descriptors were tested. The SAP_pos_CDR HIC p values (1.2e-12 on 137, 2.5e-06 on 2024) survive Bonferroni correction for 150 tests (threshold 3.3e-04) on both sets. The replication on the independent Jain 2024 set is the stronger evidence, not the p value alone.

Therapeutics SAP_pos_CDR values, from results/deepsp_v3.md: nivolumab 18.78 (lowest), adalimumab 27.50, cemiplimab 27.32, durvalumab 32.17, ipilimumab 33.24, avelumab 33.63, cetuximab 34.88, pembrolizumab 36.01, trastuzumab 37.20, atezolizumab 38.11 (highest). The ranked output with DeepSP, results/ranked_deepsp.csv, gives the same values to four decimal places: durvalumab 32.1677, atezolizumab 38.1077, pembrolizumab 36.0147, cetuximab 34.8771, cemiplimab 27.3198, trastuzumab 37.1998, adalimumab 27.4968, avelumab 33.6270, nivolumab 18.7768, ipilimumab 33.2434.

### 5.3 ESM-2 t6 and t12

Source: results/benchmark_v3.md, results/esm2_analysis.json, results/esm2_t12_analysis.json.

Table 9. ESM-2 PLL vs good.

| Model | Jain 137 AUC | Jain 2024 AUC | HIC rho 137 | HIC rho 2024 | Top 10 percent, Jain 137 | Top 10 percent, Jain 2024 | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| t6, esm2_t6_8M_UR50D | 0.629 | 0.361 | -0.214, p 0.012 | 0.041, p 0.792 | 6 of 14 good, 1.09x, p 0.791 | 0 of 4 good, 0.00x, p 0.580 | Does not ship |
| t12, esm2_t12_35M_UR50D | 0.580 | 0.439 | -0.143, p 0.094 | -0.103, p 0.513 | 7 of 14 good, 1.27x, p 0.425 | 0 of 4 good, 0.00x, p 0.580 | Does not ship |

Other assays, t6, Jain 137: AC-SINS rho 0.045 p 0.601, CSI-BLI rho 0.077 p 0.371, SAS rho 0.012 p 0.892, SGAC-SINS rho 0.137 p 0.111. Jain 2024: AC-SINS rho 0.091 p 0.562. Nothing significant except the t6 HIC signal on Jain 137, which did not replicate.

Other assays, t12, Jain 137: AC-SINS rho 0.008 p 0.930, CSI-BLI rho 0.041 p 0.637, SAS rho -0.072 p 0.403, SGAC-SINS rho 0.054 p 0.530. Jain 2024: AC-SINS rho 0.023 p 0.882. Nothing significant anywhere. The t6 HIC signal is gone in t12.

Both models fail the both sets rule: they beat v2 on Jain 137 AUC and lose on Jain 2024 AUC. t12 is also worse than t6 on Jain 137. A bigger model from the same family did not reverse the held out failure. It weakened the one signal t6 had.

### 5.4 Ranked examples

Source: results/ranked_v2.csv, results/ranked_deepsp.csv.

Table 10. The 10 KEGG examples, v2 rank, no DeepSP.

| Name | Front | Action | Total score | Humanness percent | Flags |
| --- | --- | --- | --- | --- | --- |
| durvalumab | 1 | make first | 88 | 97.9 | None |
| atezolizumab | 1 | make first | 87 | 86.0 | None |
| pembrolizumab | 2 | later | 90 | 68.8 | Methionine in CDR-H3 |
| cetuximab | 2 | later | 73 | 61.5 | None |
| cemiplimab | 2 | later | 62 | 86.5 | High mean hydrophobicity |
| trastuzumab | 3 | later | 87 | 82.4 | Methionine in CDR-H3 |
| adalimumab | 3 | later | 75 | 94.4 | None |
| avelumab | 3 | later | 73 | 94.4 | High mean hydrophobicity |
| nivolumab | 4 | deprioritise | 76 | 94.9 | CDR-H3 length outlier |
| ipilimumab | 4 | deprioritise | 76 | 96.4 | None |

Counts: 2 make first, 6 later, 2 deprioritise.

Table 11. The same 10, with DeepSP.

| Name | Front | Action | Total score | SAP_pos_CDR | DeepSP flag |
| --- | --- | --- | --- | --- | --- |
| durvalumab | 1 | make first | 88 | 32.1677 | No |
| atezolizumab | 1 | review flags first | 87 | 38.1077 | Yes |
| pembrolizumab | 2 | later | 90 | 36.0147 | Yes |
| cetuximab | 2 | later | 73 | 34.8771 | Yes |
| cemiplimab | 2 | later | 62 | 27.3198 | No |
| trastuzumab | 3 | later | 87 | 37.1998 | Yes |
| adalimumab | 3 | later | 75 | 27.4968 | No |
| avelumab | 3 | later | 73 | 33.6270 | No |
| nivolumab | 4 | deprioritise | 76 | 18.7768 | No |
| ipilimumab | 4 | deprioritise | 76 | 33.2434 | No |

Counts with DeepSP: 1 make first, 1 review flags first, 6 later, 2 deprioritise. The flag cut is SAP_pos_CDR over 34.42.

### 5.5 Targets

Source: data/targets.csv, src/v2/targets.py. 15 competitors, 5 per target.

| Target | Competitor | Modality | Sponsor | Mechanism | Status |
| --- | --- | --- | --- | --- | --- |
| CD40 | selicrelumab | antibody | Roche | agonist mAb | Phase I |
| CD40 | mitazalimab | antibody | Alligator Bioscience | agonist mAb | Phase Ib/II |
| CD40 | sotigalimab | antibody | Apexigen | agonist mAb | Phase I/II |
| CD40 | iscalimab (CFZ533) | antibody | Novartis | antagonist mAb | Phase II |
| CD40 | CDX-1140 | antibody | Celldex | agonist mAb | Phase I |
| GITR | TRX518 | antibody | Leap Therapeutics | agonist mAb | Phase I |
| GITR | BMS-986156 | antibody | Bristol Myers Squibb | agonist mAb | Phase I/II |
| GITR | MK-4166 | antibody | Merck | agonist mAb | Phase I completed |
| GITR | AMG 228 | antibody | Amgen | agonist mAb | Terminated |
| GITR | MEDI1873 | ligand-Fc | AstraZeneca | hexameric GITRL | Phase I |
| CXCR4 | plerixafor | small molecule | Sanofi/Genzyme | antagonist | FDA approved 2008 |
| CXCR4 | motixafortide | peptide | BioLineRx | antagonist | FDA approved 2023 |
| CXCR4 | mavorixafor | small molecule | X4 Pharmaceuticals | antagonist | FDA approved 2024 |
| CXCR4 | ulocuplumab | antibody | Bristol Myers Squibb | antagonist mAb | Phase I/II |
| CXCR4 | balixafortide | peptide | Polyphor | antagonist | Phase I |

Notes and sources for each row are in data/targets.csv. Status is a snapshot from 3 December 2026.

## 6. Discussion and limitations

What improved, and what did not, is stated in results/benchmark_v2.md and repeated here because it is the main finding. What improved: CDR-H3 is found in 137 of 137 (was 122), the variable domain cut is exact on all 20 KEGG chains (was off by up to 7 residues), humanness is a real axis, thresholds are real percentiles, and every flag now carries a measured precision and recall. What did not improve: the ranking itself. The total score, the equal weight total, and the Pareto front all fail to separate good from not good on Jain 137 and on Jain 2024. Use v2 to order reading and to flag risks, never to drop a candidate.

The DeepSP result is real, and it is narrow. It is the first score in this project that beats v2 on both Jain sets, and it is also the first with a clear scope limit: HIC, not AC-SINS, not good vs bad on its own. Good is defined as HIC under 10 and AC-SINS under 5, so the AUC vs good is driven by the HIC half. The 2024 set has only 10 good antibodies, so its AUC confidence intervals are wide. The axis should be presented as a measured HIC risk signal, not as a developability verdict.

The ESM-2 result is a closed thread for the masked PLL method. t6 gave a significant HIC correlation on Jain 137 that did not replicate, and the bigger t12 model gave no significant correlation on either set and a worse AUC than t6 on Jain 137. A bigger model from the same family did not help. Only a cheaper ESM-2 method, a single pass or embedding score rather than full masked PLL, is still an open thread, with the same both sets gate. Cost also matters: t6 took about 33 hours for 10,000 designs on this machine, t12 would take about 5 days.

Limitations, in full:

- Sequence only. No structure, no docking, no binding prediction. DeepSP SAP_pos_CDR is the one exception to sequence only proxies, and it is HIC only.
- Aggregation and solubility are homemade proxies, not Aggrescan, TANGO, SAP, CamSol, or Protein-Sol. The aggregation proxy points the wrong way on Jain AC-SINS.
- Liabilities have no context. Framework and CDR count the same. No tryptophan oxidation, no unpaired cysteine check.
- Humanness is whole variable region identity, CDRs included. It is not an immunogenicity proof. No T cell epitope model is included.
- The benchmark is 137 antibodies from 2017 plus 43 from 2024. All reached the clinic, so there are no true failures in it.
- The ranker was not trained. That is a strength for honesty and a weakness for accuracy. A trained model would need far more labelled data and a leakage free split, which this project does not have.
- IgFold did not run, so no structure based surface patch was measured. That is the largest missing piece, and it is gated, not technical: it needs a fresh go-ahead naming IgFold specifically.

## 7. What ships and what does not

| Item | Verdict | Reason, with source |
| --- | --- | --- |
| v2 ranker, Pareto fronts, flags, humanness | Ships | results/benchmark_v2.md. Use to order reading and flag risks, never to drop a candidate. |
| DeepSP SAP_pos_CDR, HIC risk axis only | Ships | results/deepsp_v3.md, results/benchmark_v3.md. AUC 0.706 and 0.745, HIC rho 0.560 and 0.649, both sets. |
| DeepSP SAP_pos_CDRH3 | Does not ship as a separate axis | results/deepsp_v3.md. Passes numerically, nearly identical to CDR, CDR is the recommended single axis. |
| DeepSP 3 descriptor combo | Does not ship | results/deepsp_v3.md. AUC 0.719 and 0.721, adds nothing over SAP_pos_CDR alone on 2024. |
| Any SCM descriptor | Does not ship | results/deepsp_v3.md. Signal on 137 did not replicate on 2024. |
| ESM-2 t6 PLL | Does not ship | results/benchmark_v3.md, results/esm2_analysis.json. AUC 0.629 and 0.361, fails both sets rule. |
| ESM-2 t12 PLL | Does not ship | results/benchmark_v3.md, results/esm2_t12_analysis.json. AUC 0.580 and 0.439, fails both sets rule. |
| IgFold structure patch | Not run, no verdict possible | results/igfold_v3.md. Blocked twice, licence non-commercial only. |

## 8. Future work

From FUTURE_ROADMAP.md and the v3 verdict in results/benchmark_v3.md, in order:

1. Blind test on ImmunitoAI data. 100 past designs with known lab outcomes, run blind, scored with `python3 -m src.cli feedback`. This is the only test that can tell whether the flags work on real ImmunitoAI designs. If the flags are wrong on that data, drop the tool.
2. IgFold, only with a fresh go-ahead naming IgFold specifically. Install CPU torch and igfold 1.0.1 in the clean venv already created, run one example antibody at a time with timeout, measure time and memory, then the 10 examples, compute surface hydrophobic patch area from predicted coordinates, check correlation on both Jain sets, ship only if it beats v2 on both and changes the shortlist explainably. Keep the non-commercial licence limit in all docs.
3. Cheaper ESM-2 method. Single pass or embedding score, not full masked PLL, retested with the same both sets gate, because the Jain 137 HIC lead was real but did not replicate and cost is prohibitive.
4. A learned developability feature judged on ImmunitoAI data, not on Jain, only if the blind test in step 1 says the flags are useful.
5. Animal data, CMC, and IND limits, as laid out in FUTURE_ROADMAP.md, only when the tool has real lab validation. None of that is claimed here.

## 9. Appendix

### A. Exact commands

```
python3 -m src.cli --help
python3 -m src.cli --version
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_v2.csv
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_deepsp.csv --deepsp results/deepsp_therapeutics.csv
python3 -m src.cli benchmark
python3 -m src.cli feedback past_designs.csv -o results/feedback.json --format json
python3 -m src.cli cards examples/therapeutics.fasta -o results/cards
python3 -m src.cli targets
python3 -m src.cli targets --target CD40
python3 -m src.cli targets --format json
bash scripts/run_all_v2.sh
python3 -m unittest discover -s tests
python3 data/build_dataset.py
python3 data/build_germlines.py
```

### B. File list, deliverables

- README.md, this report REPORT.md, ImmunitoAI_Triage_Ranker_Report.xlsx, LEARN_PACK.md, OUTREACH_DRAFT.md, CEO_BRIEF_v3.md, BOSS_LEARN_v3.md.
- Code: src/cli.py, src/config.py, src/ranker.py, src/metrics.py, src/benchmark.py, src/v2/ (ranker, pareto, flags, humanness, numbering, reference, targets, lab_feedback, report, metrics, benchmark, cli).
- Data: data/targets.csv (15 rows), data/manifest.json, data/SOURCES.md, examples/therapeutics.fasta (10 antibodies).
- Results: results/benchmark.md, results/benchmark_v2.md, results/benchmark_v3.md, results/deepsp_v3.md, results/deepsp_v3.json, results/igfold_v3.md, results/esm2_analysis.json, results/esm2_t12_analysis.json, results/ranked_v2.csv, results/ranked_deepsp.csv, results/deepsp_jain137.csv (137 rows), results/deepsp_jain2024.csv (43 rows), results/esm2_t12_jain137.csv (137 rows), results/esm2_t12_jain2024.csv (43 rows), results/FINAL_SCREENSHOT.png.
- Tests: tests/test_ranker.py (9), tests/test_v2.py (22), tests/test_deepsp.py (3), tests/test_cli.py (26), tests/test_esm2_t12.py (5). Total 65, all pass.

### C. Sources for every number

- v2 benchmark, flags, humanness, Pareto, false negative rate: results/benchmark_v2.md.
- DeepSP, all 30 descriptors, validation, timings: results/deepsp_v3.md and results/deepsp_v3.json.
- ESM-2 t6: results/benchmark_v3.md and results/esm2_analysis.json.
- ESM-2 t12: results/benchmark_v3.md and results/esm2_t12_analysis.json.
- IgFold status and licence: results/igfold_v3.md and results/igfold_v3.json.
- Ranked examples: results/ranked_v2.csv and results/ranked_deepsp.csv.
- Targets: data/targets.csv.
- ImmunitoAI background: CEO_BRIEF_v3.md and RESEARCH.md.
- Learn pack and outreach draft: LEARN_PACK.md (2,530 words) and OUTREACH_DRAFT.md (194 words). Nothing was sent to ImmunitoAI.
