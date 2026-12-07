# Antibody Triage Ranker

A command line tool that ranks antibody candidates by developability, from sequence only. It answers one question: which designs are worth making first?

Version: triage 3.1.0 (ranker 2.0.0). Tests: 65 pass. Date of this README: 7 December 2026. Author: Meda Anil Kumar, Computer Science Engineering. GitHub: anilkumara9.

## System design

![System design diagram](docs/diagram/system-design.png)

Full explanation, rebuild commands, light and dark versions: [docs/SYSTEM_DESIGN.md](docs/SYSTEM_DESIGN.md). Dark image: [docs/diagram/system-design-dark.png](docs/diagram/system-design-dark.png). Interactive HTML: [docs/diagram/system-design.html](docs/diagram/system-design.html).

## Tech stack

| Layer | Technology | Used for | Version / note |
| --- | --- | --- | --- |
| Language | Python | All ranker, benchmark, and experiment code | 3.10 or newer, CPU only, no GPU |
| Ranker core | Python standard library only | FASTA parsing, variable domain cut, CDR-H3 finder, 8 axes, Pareto ranking, hard flags, CLI | No new dependency for the shipped ranker |
| Benchmark | scipy | Spearman correlation, AUC, bootstrap | scipy >= 1.11, from requirements.txt |
| Numbering validation | ANARCII | Validated the CDR-H3 finder against 137 Jain and 10 KEGG antibodies | 2.0.8, pip, no HMMER |
| DeepSP, experiment only | TensorFlow, tf-keras | Generated SAP_pos_CDR descriptors from sequences | TensorFlow 2.22.0 CPU, tf-keras 2.22.0, separate venv, repo commit 86cd81dc, MIT licence. The ranker does not run TensorFlow, it reads a supplied descriptor CSV |
| ESM-2, experiment only | PyTorch, ESM-2 | Mean per-residue pseudo-log-likelihood of VH, t6 8M and t12 35M | CPU only, about 44 seconds per sequence for t12. Both models do not ship |
| IgFold | IgFold 1.0.1, PyTorch | Not run, blocked twice, gated | Licence non-commercial only, needs a go-ahead naming IgFold specifically |
| Excel report | openpyxl | ImmunitoAI_Triage_Ranker_Report.xlsx, 8 sheets | Built from the real result CSVs, numbers stored as numbers |
| Screenshot | Pillow | results/FINAL_SCREENSHOT.png, from verified numbers, not a mockup | Dark navy, white text |
| System design diagram | stack-diagram skill, caru-ini/stack-diagram | docs/diagram/system-design.html, PNG light and dark | Installed with npx skills add, commit 1b3759, nothing posted to its public gallery |
| Version control | Git, GitHub | Repo anilkumara9/immunitoai-triage-ranker, main branch | Public, 1 commit at push, 169 files |
| Data | Public data only | Jain 2017 (137 antibodies), Jain 2024 (43 antibodies), Thera-SAbDab, IMGT 129 human germline V genes, KEGG 10 examples | No private ImmunitoAI data used, sources in data/SOURCES.md |

What is not in the stack: no web UI, no database, no web server, no paid API, no GPU, no binding prediction model.

## Files in this repo

| File | What it is |
| --- | --- |
| README.md | This file |
| REPORT.md | Full project report, 11 tables, every number cites its source file |
| ImmunitoAI_Triage_Ranker_Report.xlsx | Excel report, 8 sheets: Cover, Benchmark_Summary, Ranked_Examples, Ranked_DeepSP, Jain137_ESM2_t12, Jain2024_ESM2_t12, DeepSP_Jain, Targets |
| docs/SYSTEM_DESIGN.md | System design explanation, with diagram links and rebuild commands |
| docs/diagram/system-design.png | System design diagram, light |
| docs/diagram/system-design-dark.png | System design diagram, dark |
| docs/diagram/system-design.html | System design diagram, interactive HTML, source of truth |
| results/FINAL_SCREENSHOT.png | Latest verified results screenshot, triage 3.1.0, 65 tests pass |
| results/FINAL_SCREENSHOT_v4.png | Same screenshot, versioned file name |
| LEARN_PACK.md | Learn pack, 2,530 words, 10 question quiz, pass mark 8 of 10 |
| OUTREACH_DRAFT.md | Outreach draft to Aridni Shah and Trisha Chatterjee, 194 words, not sent |
| CEO_BRIEF_v3.md | CEO brief, the blind test ask: 100 past designs |
| BOSS_LEARN_v3.md | Plain words guide so Meda Anil Kumar can explain every part |
| config.json | One config file: weights, flag cuts, percentiles, 50 MB cap, file paths |
| src/cli.py | One entry point, triage 3.1.0, subcommands rank, benchmark, feedback, cards, targets |
| results/benchmark_v3.md | v3 benchmark, DeepSP and ESM-2 t6 and t12 results |
| results/benchmark_v2.md | v2 benchmark, with DeepSP section appended |
| results/deepsp_v3.md | DeepSP setup, licence, and results |
| results/esm2_t12_analysis.json | ESM-2 t12 numbers, AUC 0.580 / 0.439 |
| data/targets.csv | 15 competitors, CD40, GITR, CXCR4 |

## What it does and does not do

What it does:

- Takes heavy and light chain antibody sequences in FASTA format.
- Cuts each chain to its variable domain, finds CDR-H3, and scores eight separate developability axes.
- Ranks candidates by Pareto front, so no single made up total decides the order.
- Adds hard flags with a plain reason for each flag.
- Adds one DeepSP axis, SAP_pos_CDR, when a DeepSP descriptor file is supplied. That axis is HIC risk only.
- Writes one Markdown candidate card per antibody on request.
- Scores past designs with known lab outcomes and reports which flags predicted failure, so a lab can test the tool on its own data.
- Prints a competitor table for CD40, GITR, and CXCR4.

What it does not do:

- It does not predict binding or affinity. No binding claim is made anywhere in this repo.
- It does not predict AC-SINS, except through the charge axes, which are trade offs, not predictors.
- It does not drop a candidate. The actions are a reading order: make first, review flags first, later, deprioritise.
- It does not run DeepSP, ESM-2, or IgFold itself. DeepSP values are read from a supplied descriptor file. ESM-2 values are experiments only, kept in results.
- It does not use any private ImmunitoAI data. All benchmarks use public data.

## Who it is for

Built for ImmunitoAI, Bengaluru, for Dr Aridni Shah, CEO, and Trisha Chatterjee, CTO. Their platform AbInitio designs 1,000 to 10,000 antibodies per target. Making a few takes about a week. Making a large library takes 6 to 8 weeks. The bottleneck is choosing which designs to make first, not generating more designs. This tool is a coarse filter for that choice.

It is also for the person who has to explain it: Meda Anil Kumar, Computer Science Engineering. The learn pack LEARN_PACK.md explains every part in plain words, with a 10 question self quiz. Do not send anything to ImmunitoAI until the quiz pass mark of 8 of 10 is met.

## Quickstart

Rank the 10 approved example antibodies:

```
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_v2.csv
```

Result on those 10 examples: 2 make first (durvalumab, atezolizumab), 6 later, 2 deprioritise (nivolumab, ipilimumab). Nivolumab is deprioritised because its CDR-H3 is 6 residues, outside the clinical range of 8 to 18. Nivolumab is an approved drug, which is exactly why the action is a reading order, not a verdict.

Rank the same 10 with the DeepSP HIC axis:

```
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_deepsp.csv --deepsp results/deepsp_therapeutics.csv
```

Result: 1 make first (durvalumab), 1 review flags first (atezolizumab, SAP_pos_CDR 38.1), 6 later, 2 deprioritise. The DeepSP flag changes atezolizumab from make first to review flags first. It does not change its total score.

## Install

Python 3.10 or newer. The ranker itself uses the standard library only. Only scipy is needed, for the benchmark correlation.

```
pip install -r requirements.txt
```

No paid API, no GPU, no wet lab, no account. No ImmunitoAI private data was used.

To rerun the public data download, with checksums and a manifest:

```
python3 data/build_dataset.py
python3 data/build_germlines.py
```

## CLI reference

One entry point, five subcommands. Every command has `--help`. Plain text output only, no colours, no emojis, so output can be piped.

```
python3 -m src.cli --help
python3 -m src.cli --version
```

### rank

Rank a FASTA file. Headers must end in `_H` for heavy and `_L` for light, for example `>trastuzumab_H` and `>trastuzumab_L`. FASTA files over the 50 MB cap in config.json are rejected.

```
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_v2.csv
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_v2.csv --json results/ranked.json --top 20
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_v2.csv --cards results/cards
```

Output is a CSV sorted by Pareto front, then by total score inside a front. Each row has all axes, the front number, the hard flags, and the triage action. One bad candidate never aborts a run. Bad candidates are skipped, logged to stderr, and listed in `<output>.errors.txt`. If no candidate scores, the exit code is 2.

Rank with the DeepSP axis. Give a descriptor CSV with Name and SAP_pos_CDR columns. Heavy_Chain and Light_Chain are optional, used for matching by sequence when present. The value is added as its own column and flag, HIC only, never part of the total score. Without this file the ranker works exactly as v2 did, and says so.

```
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_deepsp.csv --deepsp results/deepsp_therapeutics.csv
```

### benchmark

Rerun the v2 benchmark. It writes results/benchmark_v2.md and appends DeepSP SAP_pos_CDR stats when the descriptor CSVs are present.

```
python3 -m src.cli benchmark
```

### feedback

Score past designs with known lab outcomes. Input CSV needs name, heavy, light, lab_outcome (pass or fail), failure_mode optional. Output is per-flag precision and recall, the false negative rate, and which flags predicted failure. This is the command for the test the CEO brief asks for: 100 past designs, blind.

```
python3 -m src.cli feedback past_designs.csv -o results/feedback.json --format json
```

### cards

Write one Markdown candidate card per antibody.

```
python3 -m src.cli cards examples/therapeutics.fasta -o results/cards
```

With `rank --cards`, only front 1 candidates get cards. With `cards`, every candidate gets a card.

### targets

Print the competitor table for CD40, GITR, and CXCR4. 15 competitors in total.

```
python3 -m src.cli targets
python3 -m src.cli targets --target CD40
python3 -m src.cli targets --format json
```

Status is a snapshot from 3 December 2026. Check ClinicalTrials.gov before quoting a phase in a meeting.

### Run everything

Run all tests, the benchmark, and the unified CLI in one command:

```
bash scripts/run_all_v2.sh
```

Or run each part:

```
python3 -m unittest discover -s tests -v
python3 -m src.cli benchmark
```

Old commands: the v1 positional form `python3 -m src.cli <fasta> -o <csv>` is removed, use `rank`. `python3 -m src.v2.cli` still works as a deprecated shim that forwards to `rank` and warns on stderr. `python3 -m src.v2.benchmark` still works; `benchmark` is the same run with the DeepSP section appended.

## Input and output formats

Input, rank and cards:

- FASTA file, one heavy and one light chain per antibody.
- Headers end in `_H` and `_L`.
- Maximum file size 50 MB, from config.json, changeable with `--max-mb`.

Input, feedback:

- CSV with columns name, heavy, light, lab_outcome (pass or fail), failure_mode optional.
- Rows with no heavy chain, or with a lab_outcome other than pass or fail, are skipped and reported.

Input, DeepSP descriptor:

- CSV with columns Name and SAP_pos_CDR.
- Heavy_Chain and Light_Chain are optional, used for matching by sequence when present.
- Example file: results/deepsp_therapeutics.csv, 10 rows, from the v3 TensorFlow run.

Output, rank:

- CSV with 36 columns: name, version, vh_len, vl_len, vh_method, vl_method, pareto_front, dominated_by, action, flags, agg_hot_windows, mean_kd, liabilities_total, acsins_charge_risk, hic_charge_risk, cdr_h3_len_risk, humanness, fv_charge, fv_pi, vh_charge, vl_charge, cdr_h3_len, cdr_h3_seq, cdr_h3_found, motif_liabilities, met_count, liability_positions, hot_positions, vh_identity, vl_identity, mean_identity, total_score, equal_total, reason, sap_pos_cdr, deepsp_note.
- Optional JSON with the same rows, plus tool version, config version, DeepSP note, and action counts.
- Optional Markdown cards, one per front 1 candidate with `rank --cards`, one per candidate with `cards`.

Output, feedback:

- Text report, or JSON with `--format json`. Per-flag precision and recall, false negative rate, and counts of passes and failures per action.

## How ranking works

### Variable domain cut and CDR-H3

A full length chain is cut at the end of the framework 4 motif (WGQG for heavy, FGQG for light, with variants). That cut is exact on all 20 chains of the 10 KEGG examples, error 0 residues. The old fixed 120/107 cut is kept only as a labelled fallback and was used on 0 of 20 chains.

CDR-H3 is found between the conserved cysteine motifs (YYC, YFC, YFCA, LCG, FYC) and the tryptophan motifs (WGQG, WGRG, WGKG, WGAG, WGPG, WDQG). The end is the earliest motif after the start. It is found in 137 of 137 Jain antibodies. Version 1 found 122 of 137.

### The eight axes

Each axis is reported separately. Lower is better on every axis in the Pareto sort. Humanness is stored negated for the sort and shown as a percent in the CSV.

| Axis | What it measures | Honest label |
| --- | --- | --- |
| agg_hot_windows | Hydrophobic windows in VH and VL separately, 5 residues wide, Kyte-Doolittle mean over 2.0 | Proxy, not Aggrescan or SAP. Points the wrong way on Jain AC-SINS. |
| mean_kd | Mean hydrophobicity of the variable region | Proxy, not CamSol. No solubility assay in the benchmark, so untested. |
| liabilities_total | Chemical liability motifs plus every methionine, with positions | Count only. No context: framework and CDR count the same. |
| acsins_charge_risk | Absolute Fv charge | Trade off axis 1. Higher absolute charge goes with worse AC-SINS on Jain. |
| hic_charge_risk | Negative Fv charge | Trade off axis 2. Higher charge goes with lower HIC on Jain. |
| cdr_h3_len_risk | CDR-H3 length distance from the Jain median of 12 | Length only, not shape or chemistry. |
| humanness | Mean identity to the closest human germline V gene | Real germline comparison, whole variable region, CDRs included. Not an immunogenicity proof. |
| sap_pos_cdr | DeepSP SAP_pos_CDR, learned surface descriptor for CDR regions | HIC only. HIC rho 0.560 on Jain 137, 0.649 on Jain 2024, oriented AUC 0.706 and 0.745. No AC-SINS signal. Needs a DeepSP descriptor file; the ranker does not run TensorFlow. |

Humanness compares each chain to 129 human germline V genes (55 IGHV, 41 IGKV, 33 IGLV), functional *01 alleles only, translated from the IMGT V-QUEST reference directory. Jain median identity is 84.9 percent. Thera-SAbDab therapeutics median is 89.1 percent. Cetuximab, which is chimeric, scores 61.5 percent, the lowest of the 10 KEGG examples.

### Pareto front

The Pareto sort uses three axes: agg_hot_windows, liabilities_total, and acsins_charge_risk. The other axes are shown on every row and used for flags. Why three and not seven: measured on Jain 137, all seven axes put 123 of 137 on front 1, which is no ranking at all. Four axes put 104 on front 1. Three put 13 on front 1, with fronts spread from 1 to 11. Full numbers are in results/benchmark_v2.md.

### Hard flags

Flags use real Jain 137 percentiles, computed by scripts/compute_reference.py and checked on every benchmark run. Hot windows over 8, mean hydrophobicity over -0.198, motif liabilities over 6, net charge outside -3.29 to 5.65, pI outside 5.25 to 9.56, CDR-H3 length outside 8 to 18, methionine in CDR-H3, and SAP_pos_CDR over 34.42, the Jain 137 median for not good antibodies. A flag changes the action to "review flags first". It never drops a candidate. A CDR-H3 that was not found is missing data, not a flag.

Flag precision and recall on Jain 137, from results/benchmark_v2.md:

| Flag | Flagged | Precision | Recall |
| --- | --- | --- | --- |
| Many aggregation hotspots | 4 | 1.000 | 0.048 |
| Many chemical liabilities | 2 | 1.000 | 0.024 |
| CDR-H3 length outlier | 12 | 0.750 | 0.108 |
| High mean hydrophobicity | 8 | 0.750 | 0.072 |
| Net charge outside clinical range | 13 | 0.692 | 0.108 |
| Methionine in CDR-H3 | 36 | 0.667 | 0.289 |
| pI outside clinical range | 14 | 0.500 | 0.084 |

High precision, low recall: a flag is a warning worth reading, not a screen.

### Total score

The total score is the v1 weighted total: aggregation 30, solubility 25, liabilities 20, charge 15, CDR-H3 10. Those weights are arbitrary, not fitted, and not justified by any source. Equal weights give almost the same ranking: rank correlation 0.954, top 13 overlap 10 of 13. The total is a secondary sort only, inside a Pareto front. The DeepSP value is never part of the total score.

### Config

All thresholds, weights, and file paths live in one file, config.json at the repo root, loaded by src/config.py. The ranker reads it for the 50 MB input cap, the germline and targets paths, and the benchmark output path. The benchmark records the config version in results/benchmark_v2.md. There is no hidden default that differs from the file: src/config.py holds a copy of the same values for use only when config.json is missing, and a test checks that the file and the copy are identical, and that the weights and flag cuts match src/ranker.py and src/v2/reference.py.

## Benchmark results

Data: Jain et al. 2017, 137 clinical antibodies, five measured assays (HIC, AC-SINS, CSI-BLI, SAS, SGAC-SINS). Good was defined before scoring as HIC under 10 minutes and AC-SINS under 5 nm. That is 54 good out of 137 (39.4 percent). Second benchmark: Jain 2024 assessment, 43 antibodies, HIC and AC-SINS, zero sequence overlap with Jain 137, held out by study. 10 good out of 43 (23.3 percent). Full numbers are in results/benchmark_v2.md and results/benchmark_v3.md. The Excel workbook ImmunitoAI_Triage_Ranker_Report.xlsx carries the same numbers in tables.

| Signal | Jain 137 AUC vs good | Jain 2024 AUC vs good | HIC rho, Jain 137 | HIC rho, Jain 2024 | Verdict |
| --- | --- | --- | --- | --- | --- |
| v2 total score | 0.522 | Not reported as AUC in benchmark v2; top 10 percent holds 0 of 4 good | 0.027, p 0.758 | -0.116, p 0.458 | Does not predict. Kept as secondary sort only. |
| Pareto front 1 | Front rank AUC 0.574 | Front 1 holds 0 good out of 7 | Not applicable | Not applicable | Enrichment 0.78x on Jain 137. Does not find winners. |
| DeepSP SAP_pos_CDR, HIC only | 0.706 oriented, 95 percent CI 0.612 to 0.789 | 0.745 oriented, 95 percent CI 0.600 to 0.882 | 0.560, p 1.2e-12 | 0.649, p 2.5e-06 | Ships, HIC risk axis only. |
| ESM-2 t6 PLL | 0.629 | 0.361 | -0.214, p 0.012 | 0.041, p 0.792 | Does not ship. Fails the both sets rule. |
| ESM-2 t12 PLL | 0.580 | 0.439 | -0.143, p 0.094 | -0.103, p 0.513 | Does not ship. Fails the both sets rule. |

More detail, all from the benchmark files:

- v2 total score, Jain 137: Spearman near zero on every assay (HIC 0.027, AC-SINS 0.016, CSI-BLI 0.058, SAS -0.024, SGAC-SINS 0.061). None is significant. Top 10 percent by total holds 7 good out of 13 (53.8 percent), enrichment 1.37x, binomial p 0.216, not significant.
- Pareto front 1, Jain 137: 13 candidates, 4 good (30.8 percent), enrichment 0.78x, binomial p 0.820. Front 1 is worse than random.
- False negative rate: 0.796. That share of good antibodies sits in deprioritise. On Jain 137, deprioritise holds 94 candidates, 43 good (45.7 percent), more good than front 1 holds. Do not drop a candidate because it is not on front 1.
- Jain 2024 confirms it: top 10 percent by total holds 0 good out of 4, front 1 holds 0 good out of 7. The ranking does not generalise to a new study.
- The one real signal in v2 is charge. Absolute charge vs HIC rho -0.343, vs AC-SINS rho +0.211. Charge helps one assay and hurts the other. That is why v2 shows it as two axes.
- DeepSP SAP_pos_CDR, Jain 137: median good 28.88, median not good 34.42. AC-SINS rho 0.064 on Jain 137 and 0.166 on Jain 2024, neither significant. No SCM descriptor ships: SCM_neg looked good on Jain 137 for AC-SINS but gave rho 0.003 on Jain 2024. The 3 descriptor combo gives AUC 0.719 on Jain 137 and 0.721 on Jain 2024, but adds nothing over SAP_pos_CDR alone on Jain 2024, so it does not ship.
- ESM-2 t6: model esm2_t6_8M_UR50D, mean per-residue pseudo-log-likelihood of VH, CPU, about 12 seconds per sequence, Jain 137 in 1632.5 seconds, Jain 2024 in 522.4 seconds. Top 10 percent on Jain 137 holds 6 good out of 14, enrichment 1.09x, p 0.791, not significant. Top 10 percent on Jain 2024 holds 0 good out of 4.
- ESM-2 t12: model esm2_t12_35M_UR50D, same method, CPU, about 44 seconds per sequence, about 2 hours 13 minutes for both sets. Top 10 percent on Jain 137 holds 7 good out of 14, enrichment 1.27x, p 0.425, not significant. Top 10 percent on Jain 2024 holds 0 good out of 4. At this speed, screening 10,000 designs would take about 5 days on this machine.
- IgFold: not run. Blocked twice by execution risk checks before install. No numbers exist, none are claimed. Licence is JHU Academic Software License Agreement, non-commercial use only. It needs a fresh go-ahead naming IgFold specifically before a third try.

Ship rule used throughout v2 and v3: a new signal ships only if it beats v2 on both Jain 137 and Jain 2024, with no weights fitted after seeing test data. DeepSP SAP_pos_CDR is the only signal that passes. ESM-2 t6 and t12 both fail it.

## Limitations

- Sequence only. No structure, no docking, no binding prediction. DeepSP SAP_pos_CDR is the one exception to sequence only proxies: it is a learned descriptor, and it is HIC only.
- The ranking does not predict lab assays. Total AUC 0.522, front AUC 0.574, front 1 enrichment 0.78x, false negative rate 0.796. Say those numbers before showing any ranking. The DeepSP axis is the first exception, for HIC only: oriented AUC 0.706 on Jain 137 and 0.745 on Jain 2024.
- Aggregation and solubility are homemade proxies, not Aggrescan, TANGO, SAP, CamSol, or Protein-Sol. The aggregation proxy points the wrong way on Jain AC-SINS.
- Liabilities have no context. Framework and CDR count the same. No tryptophan oxidation, no unpaired cysteine check.
- Humanness is whole variable region identity, CDRs included. It is not an immunogenicity proof. No T cell epitope model is included.
- The benchmark is 137 antibodies from 2017 plus 43 from 2024. All of them reached the clinic, so there are no true failures in it. The similarity split gives 135 groups from 137 antibodies at 90 percent VH identity, so it is close to a random split and proves nothing.
- The ranker was not trained. That is a strength for honesty and a weakness for accuracy. A trained model would need far more labelled data and a leakage free split, which this project does not have.
- Jain 2024 has only 10 good antibodies, so its AUC confidence intervals are wide. DeepSP Jain 2024 CI is 0.600 to 0.882.

## Repo layout

```
config.json                 thresholds, weights, file paths; loaded by src/config.py
REPORT.md                   full project report, with source file cited for every number
ImmunitoAI_Triage_Ranker_Report.xlsx   Excel workbook with the benchmark tables and raw rows
LEARN_PACK.md               plain words learn pack, 2,530 words, 10 question self quiz
OUTREACH_DRAFT.md           outreach draft, 194 words, ready to copy, not sent
CEO_BRIEF_v3.md             brief for Dr Aridni Shah, updated with the DeepSP result
BOSS_LEARN_v3.md            plain words guide so Meda Anil Kumar can explain every part
FUTURE_ROADMAP.md           six month plan: animal data, CMC, IND, and what v3 needs
AUDIT.md                    the v1 audit this version answers
RESEARCH.md                 the research behind v2
src/cli.py                  unified interface: rank, benchmark, feedback, cards, targets
src/config.py               config loader, defaults identical to config.json
src/metrics.py              fixed low-level metrics: charge, pI, windows, CDR-H3, liabilities
src/ranker.py               fixed v1 scoring: real percentile flags, Met counting, no double count
src/benchmark.py            v1 Jain benchmark, still runnable
src/v2/__init__.py          v2 overview and layout
src/v2/reference.py         real Jain percentiles with provenance, plus the DeepSP flag cut
src/v2/numbering.py         ANARCII wrapper, motif fallback, method recorded
src/v2/humanness.py         germline identity search
src/v2/metrics/             one module per metric, one interface, registry in __init__.py
src/v2/metrics/deepsp.py    DeepSP SAP_pos_CDR HIC axis, reads a supplied descriptor, no TensorFlow in the ranker
src/v2/pareto.py            non-dominated sorting
src/v2/flags.py             hard flags from real percentiles, plus the DeepSP HIC risk flag
src/v2/ranker.py            v2 ranker: axes, fronts, flags, triage actions
src/v2/cli.py               deprecated shim, forwards to python3 -m src.cli rank
src/v2/benchmark.py         benchmark harness, writes results/benchmark_v2.md, records the config used
src/v2/targets.py           CD40, GITR, CXCR4 competitor and clinical data
src/v2/lab_feedback.py      which flags predicted failure, with precision and recall
src/v2/report.py            one page candidate card per antibody, including the DeepSP axis
data/build_dataset.py       versioned dataset builder with manifest and checksums
data/build_germlines.py     builds the human germline set from IMGT
data/manifest.json          URL, licence, date, SHA256, row count per file
data/SOURCES.md             data sources and licences
data/targets.csv            CD40, GITR, CXCR4 competitors with sources, 15 rows
data/reference/             human germline set, Thera-SAbDab CSV (1,133 therapeutics)
scripts/compute_reference.py  recomputes the Jain percentiles
scripts/run_all_v2.sh       one command: tests, benchmark, unified CLI rank with and without DeepSP
experiments/esm2_pll.py     ESM-2 pseudo-log-likelihood runner, t6 and t12
experiments/esm2_analyse.py ESM-2 analysis, AUC, per-assay rho, top 10 percent
experiments/deepsp/         DeepSP work, validation, and run scripts
tests/test_ranker.py        9 v1 tests
tests/test_v2.py            22 v2 tests: benchmark, verdicts, truncation, CDR, Pareto, CLI, humanness
tests/test_deepsp.py        3 v3 tests: DeepSP module and SAP_pos_CDR replication on both Jain sets
tests/test_cli.py           26 tests: unified CLI subcommands, config, DeepSP wiring, bad input, deprecated shim
tests/test_esm2_t12.py      5 tests: t12 CSVs, recomputed AUC, ship rule, t6 files untouched
results/benchmark.md        v1 benchmark
results/benchmark_v2.md     full v2 benchmark numbers and run log, plus the DeepSP section
results/benchmark_v3.md     v3 benchmark: ESM-2 t6, ESM-2 t12, DeepSP, IgFold status
results/deepsp_v3.md        DeepSP full record, all 30 descriptors
results/deepsp_v3.json      DeepSP machine readable summary
results/igfold_v3.md        IgFold status: blocked before install, licence findings
results/esm2_analysis.json  ESM-2 t6 analysis
results/esm2_t12_analysis.json  ESM-2 t12 analysis
results/ranked_v2.csv       the 10 KEGG examples ranked, v2
results/ranked_deepsp.csv   the 10 KEGG examples ranked with the DeepSP axis
results/deepsp_jain137.csv  DeepSP descriptors, 137 rows
results/deepsp_jain2024.csv DeepSP descriptors, 43 rows
results/esm2_t12_jain137.csv  ESM-2 t12 PLL, 137 rows
results/esm2_t12_jain2024.csv ESM-2 t12 PLL, 43 rows
results/FINAL_SCREENSHOT.png  screenshot of the current results, triage 3.1.0, 65 tests pass
```

## Tests

65 tests, all pass. Last rerun in this repo state: `python3 -m unittest discover -s tests`, 65 tests in 16.5 seconds, OK.

```
python3 -m unittest discover -s tests
```

Breakdown: 9 v1 tests, 22 v2 tests, 3 DeepSP tests, 26 CLI tests, 5 ESM-2 t12 tests.

## Licence and data sources

- This repo: no licence file is present in the repo at the time of this README. Do not assume a licence. Add one before sharing the code outside the project.
- DeepSP: MIT licence 2024 Lailabcode, repo commit 86cd81dc22f003ff6dc0b0739f9a8c1a9727c953, paper Kalejaye et al., Computational and Structural Biotechnology Journal 23:2220-2229 (2024). The ranker reads DeepSP descriptor values from a file. It does not bundle DeepSP code or models.
- ESM-2: Meta AI, esm2_t6_8M_UR50D and esm2_t12_35M_UR50D, used here as an experiment only. Neither ships.
- IgFold: JHU Academic Software License Agreement, non-commercial use only. Commercial use needs a separate written licence from Johns Hopkins Tech Ventures. IgFold was not run, installed, or bundled.
- Jain et al. 2017, 137 clinical antibodies: public benchmark data, see data/SOURCES.md and data/manifest.json.
- Jain 2024 assessment, 43 antibodies: public benchmark data, zero overlap with Jain 137, see data/SOURCES.md.
- IMGT human germline V genes: 129 genes, functional *01 alleles only, see data/build_germlines.py.
- KEGG Drug: 10 approved antibodies in examples/therapeutics.fasta, see data/SOURCES.md.
- Thera-SAbDab: 1,133 therapeutics in data/reference, see data/SOURCES.md.

## Contact and next step

Author: Meda Anil Kumar, Computer Science Engineering. GitHub: anilkumara9. Built in December 2026.

The next step is one test, and only ImmunitoAI can run it. Take 100 past designs where the lab result is already known, good and bad, and run this ranker on them blind. Then ask three questions:

1. Did the flagged candidates contain more real failures than the unflagged ones?
2. Did any real winner sit in deprioritise, and why?
3. Which flag, if any, would have saved a synthesis round?

The command is:

```
python3 -m src.cli feedback past_designs.csv -o results/feedback.json --format json
```

If the answer to the first question is no, drop the tool. If the answer is yes, the next version should add a learned developability feature judged on ImmunitoAI data, not on Jain. No job is asked for in this repo. The ask is that one test. The outreach draft is in OUTREACH_DRAFT.md, 194 words, ready to copy, not sent.
