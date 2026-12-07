# Benchmark v3

Run date: 3 December 2026. CPU only, no GPU. Every number below comes from a
real run, or is marked as not run. No weights were fitted after seeing the
test data. The ship rule for v3: a new signal ships only if it beats v2 on
BOTH Jain 137 and Jain 2024.

## V2 baseline, carried over from results/benchmark_v2.md

Jain 137, n=137, good 54 (39.4 percent). Good means HIC under 10 and
AC-SINS under 5.
- Total score AUC vs good: 0.522. Random is 0.50.
- Pareto front 1: n=13, 4 good, enrichment 0.78x, below random.
- Per-assay Spearman for the total score: HIC 0.027, AC-SINS 0.016,
  CSI-BLI 0.058, SAS -0.024, SGAC-SINS 0.061. None significant.
- False negative rate: 0.796 of good antibodies sit in deprioritise.

Jain 2024, n=43, good 10 (23.3 percent), zero overlap with Jain 137.
- Top 10 percent by total: n=4, 0 good. Front 1: n=7, 0 good.

## ESM-2 t6 PLL, measured first

Model: esm2_t6_8M_UR50D. Method: mean per-residue pseudo-log-likelihood
of the VH sequence, one masked position at a time. Script:
experiments/esm2_pll.py. Values: results/esm2_jain137.csv,
results/esm2_jain2024.csv. Analysis: results/esm2_analysis.json.

Jain 137:
- AUC vs good: 0.629. Better than v2 total score 0.522.
- HIC rho -0.214, p 0.012. Significant, right direction. The only
  significant per-assay correlation any v2 or v3 score has shown.
- AC-SINS rho 0.045, p 0.601. CSI-BLI rho 0.077, p 0.371.
  SAS rho 0.012, p 0.892. SGAC-SINS rho 0.137, p 0.111.
- Top 10 percent by PLL (n=14): 6 good, 42.9 percent, enrichment 1.09x,
  binomial p 0.791, Wilson 95 percent CI 21.4 to 67.4 percent.
  Not significant.

Jain 2024:
- AUC vs good: 0.361. Worse than random.
- HIC rho 0.041, p 0.792. AC-SINS rho 0.091, p 0.562.
- Top 10 percent by PLL (n=4): 0 good, enrichment 0.00x, p 0.580.

Cost: Jain 137 in 1632.5 seconds, Jain 2024 in 522.4 seconds, about
12 seconds per sequence. Screening 10,000 designs this way would take
about 33 hours on this machine.

Decision: does not ship. It beats v2 on Jain 137 AUC and loses on
Jain 2024 AUC. The HIC signal did not replicate. PLL stays an
experiment, not a score.

## ESM-2 t12 PLL: ran, does not ship

Model: esm2_t12_35M_UR50D. Same method as t6, mean per-residue
pseudo-log-likelihood of VH, one masked position at a time, CPU
only. Script: experiments/esm2_pll.py with --model t12
--out-prefix esm2_t12, chunked in groups of 32 sequences with a
partial CSV after each chunk and --resume support. Values:
results/esm2_t12_jain137.csv (137 rows),
results/esm2_t12_jain2024.csv (43 rows). Analysis:
results/esm2_t12_analysis.json. Test: tests/test_esm2_t12.py
recomputes AUC, good counts, and top 10 percent from the CSVs.

Jain 137:
- AUC vs good: 0.580. Better than v2 total score 0.522, worse than
  t6 at 0.629.
- HIC rho -0.143, p 0.094. Right direction, not significant. The t6
  HIC signal did not survive the bigger model.
- AC-SINS rho 0.008, p 0.930. CSI-BLI rho 0.041, p 0.637.
  SAS rho -0.072, p 0.403. SGAC-SINS rho 0.054, p 0.530.
- Top 10 percent by PLL (n=14): 7 good, 50.0 percent, enrichment
  1.27x, binomial p 0.425, Wilson 95 percent CI 26.8 to 73.2
  percent. Not significant.

Jain 2024:
- AUC vs good: 0.439. Worse than random, worse than v2 at 0.522.
  Better than t6 at 0.361, still below random.
- HIC rho -0.103, p 0.513. AC-SINS rho 0.023, p 0.882.
- Top 10 percent by PLL (n=4): 0 good, enrichment 0.00x, p 0.580.

Cost: about 2 hours 13 minutes of compute for both sets, about
44 seconds per sequence. Jain 137 finished 06:30 UTC, Jain 2024
finished 06:57 UTC on 4 December 2026. The run was interrupted
once by a runtime restart at about 05:22 UTC, which killed the
process mid-chunk; the finished first chunk of 32 sequences was
saved in the partial CSV and the run resumed with --resume, so
no finished work was lost. At this speed, screening 10,000
designs would take about 5 days on this machine.

Decision: does not ship. It beats v2 on Jain 137 AUC and loses
on Jain 2024 AUC, so it fails the both-sets rule exactly like t6,
and it is worse than t6 on Jain 137. A bigger model from the same
family did not reverse the held-out failure. PLL stays an
experiment, not a score.

## DeepSP: ran, one descriptor ships

DeepSP ran end to end in a separate venv, TensorFlow 2.22.0 CPU,
ANARCII port validated with 0 mismatches in 4352 positions against
the repo ANARCI alignment, and the repo published descriptors
reproduced to max relative diff 1.2e-05. Full record:
results/deepsp_v3.md, results/deepsp_v3.json. Values:
results/deepsp_jain137.csv (137 rows), results/deepsp_jain2024.csv
(43 rows). The stats were independently rerun by the coordinator
with the same script and match to full precision.

One descriptor ships, SAP_pos_CDR, as a lower-is-better HIC risk
axis, integrated as src/v2/metrics/deepsp.py. It reads a descriptor
value supplied in ctx, so the ranker stays free of TensorFlow.
- Jain 137: Spearman vs HIC rho 0.560, p 1.2e-12, oriented AUC 0.706.
- Jain 2024: Spearman vs HIC rho 0.649, p 2.5e-06, oriented AUC 0.745.
- Median SAP_pos_CDR on Jain 137: good 28.88, not good 34.42.
- Scope is HIC only. vs AC-SINS rho 0.064 on Jain 137 and 0.166 on
  Jain 2024, neither significant. No SCM descriptor ships: SCM_neg
  looked good on Jain 137 for AC-SINS but gave rho 0.003 on Jain
  2024. The 3-descriptor combo passes numerically (0.719 / 0.721)
  but adds nothing over SAP_pos_CDR alone on Jain 2024, so it does
  not ship either.

## IgFold: not run, blocked before install

No numbers. The clone result failed an execution-risk check, and the
check says not to run, install, import, build, or test that content
without the user saying to go ahead in plain words. That notice was
followed. Licence found before the stop: JHU Academic Software License
Agreement, non-commercial use only. Full record: results/igfold_v3.md,
results/igfold_v3.json. Ship: no.

## Verdict

One new signal ships in v3: DeepSP SAP_pos_CDR, as a HIC risk axis
only. It is the first score in this project that beats v2 on both
Jain sets, and it is also the first with a clear scope limit: HIC,
not AC-SINS, not good vs bad on its own. V2 stays the shipped
ranker, now with this axis available when a DeepSP descriptor is
supplied. Use it to order reading and to flag HIC risk, never to
drop a candidate. The ESM-2 HIC lead is closed for the masked PLL
method: t6 gave a significant HIC correlation on Jain 137 that did
not replicate, and the bigger t12 model gave no significant
correlation on either set and a worse AUC than t6 on Jain 137.
Only a cheaper ESM-2 method, a single-pass or embedding score
rather than full masked PLL, is still an open thread, with the
same both-sets gate. IgFold did not run: it was stopped again by an
execution-risk check, even after the boss said in plain words to
complete everything. That block is a safety hold, not a technical
failure, and it needs a fresh plain-words go-ahead that names
IgFold specifically before anyone tries it again.

## Run log

```
$ /home/hatch/.venvs/v2cpu/bin/python experiments/esm2_pll.py --model t6 --only 137
loading esm2_t6_8M_UR50D ...
model loaded in 28.0s
Jain 137: 137 antibodies
Jain 137 VH: done 137 seqs in 1632.5s (11.92s per seq)
wrote results/esm2_jain137.csv

$ /home/hatch/.venvs/v2cpu/bin/python experiments/esm2_pll.py --model t6 --only 2024
Jain 2024 VH: done 43 seqs in 522.4s (12.15s per seq)
wrote results/esm2_jain2024.csv

$ /home/hatch/.venvs/v2cpu/bin/python experiments/esm2_analyse.py
jain137: AUC 0.629, HIC rho -0.214 p 0.012, top10pct 6/14 good, enrichment 1.09x p 0.791
jain2024: AUC 0.361, HIC rho 0.041 p 0.792, top10pct 0/4 good, enrichment 0.00x p 0.580

$ /home/hatch/.venvs/v2cpu/bin/python experiments/esm2_pll.py --model t12 --out-prefix esm2_t12 --chunk-size 32
loading esm2_t12_35M_UR50D ... (downloaded from the fair-esm public files host, about 140 MB)
model loaded in 8.3s
Jain 137: 137 antibodies, 5 chunks of 32, 32, 32, 32, 9
Jain 2024: 43 antibodies, 2 chunks of 32, 11
interrupted once by a runtime restart at about 05:22 UTC on 4 Dec 2026, process killed mid-chunk
resumed with --resume, 32 of 137 already done, no finished work lost
wrote results/esm2_t12_jain137.csv (06:30 UTC), results/esm2_t12_jain2024.csv (06:57 UTC)
total about 2 hours 13 minutes of compute, about 44 seconds per sequence

$ /home/hatch/.venvs/v2cpu/bin/python experiments/esm2_analyse.py --prefix esm2_t12
jain137: AUC 0.580, HIC rho -0.143 p 0.094, top10pct 7/14 good, enrichment 1.27x p 0.425
jain2024: AUC 0.439, HIC rho -0.103 p 0.513, top10pct 0/4 good, enrichment 0.00x p 0.580
```
