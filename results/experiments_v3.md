# Experiments v3: ESM-2, DeepSP, IgFold

Date: 3 December 2026. CPU only, no GPU, Python 3.12.3, 4 CPUs, 8 GB RAM on the VM.
Rule for v3: a new signal ships only if it beats v2 on BOTH Jain 137 and Jain 2024.
V2 baseline for comparison: total score AUC 0.522 on Jain 137, Pareto front 1
enrichment 0.78x on Jain 137, 0 good out of 7 on front 1 in Jain 2024.

## ESM-2: ran, measured, does not ship

Model: esm2_t6_8M_UR50D, fair-esm 2.0.0, torch 2.15.0+cpu, venv /home/hatch/.venvs/v2cpu.
Weights downloaded from the fair-esm public files host: esm2_t6_8M_UR50D.pt, 30 MB,
plus the contact regression file. Model load 28 seconds.

Method: pseudo-log-likelihood (PLL) of the VH sequence. For each residue position,
that residue is masked across the whole batch and the model gives the log
probability of the true residue. Mean PLL per residue is the score. Higher PLL
means the sequence looks more like the natural antibody sequences the model
was trained on. PLL is a naturalness score, not a developability predictor,
and it is reported as such. No weights were fitted. The script is
experiments/esm2_pll.py, the analysis is experiments/esm2_analyse.py.

Time: Jain 137 VH in 1632.5 seconds (11.92 seconds per sequence, 130 masked
positions). Jain 2024 VH in 522.4 seconds (12.15 seconds per sequence).
At that speed, screening 10,000 designs would take about 33 hours on this
machine, so PLL as run here is a research measurement, not a screening tool.

### Jain 137, n=137, good 54 of 137

PLL mean range: -2.490 to -2.203.

| assay | Spearman rho | p | good direction |
|---|---|---|---|
| HIC | -0.214 | 0.012 | negative is good, so this is the right direction and significant |
| AC-SINS | 0.045 | 0.601 | negative is good, no signal |
| CSI-BLI | 0.077 | 0.371 | negative is good, no signal |
| SAS | 0.012 | 0.892 | negative is good, no signal |
| SGAC-SINS | 0.137 | 0.111 | positive is good, no signal |

AUC of PLL against good (HIC under 10 and AC-SINS under 5): 0.629.
V2 total score AUC on the same set is 0.522. PLL is the best single signal
measured so far on Jain 137, and the HIC correlation is the only significant
per-assay correlation any v2 or v3 score has shown.

Top 10 percent by PLL (n=14): 6 good, 42.9 percent, base rate 39.4 percent,
enrichment 1.09x, binomial p 0.791, Wilson 95 percent CI 21.4 to 67.4 percent.
The enrichment is not significant. The AUC looks better than the top 10
percent because AUC uses the whole ranking, not just the top slice.

### Jain 2024, n=43, good 10 of 43, held out by study, zero overlap with Jain 137

| assay | Spearman rho | p |
|---|---|---|
| HIC | 0.041 | 0.792 |
| AC-SINS | 0.091 | 0.562 |

AUC of PLL against good: 0.361, which is worse than random (0.50).
Top 10 percent by PLL (n=4): 0 good, enrichment 0.00x, binomial p 0.580.

The HIC signal from Jain 137 did not replicate on Jain 2024. On the held-out
set PLL ranks good antibodies below random. A signal that works on one set
and fails on the next is not a signal to ship.

### Decision: do not ship ESM-2 PLL as a score

The ship rule needs a win on both sets. PLL wins on Jain 137 AUC and loses
on Jain 2024 AUC. It does not ship. The PLL values are kept in
results/esm2_jain137.csv and results/esm2_jain2024.csv, and the analysis in
results/esm2_analysis.json, so a future run can reuse them without paying
the 36 minutes of compute again.

### ESM-2 t12_35M: ran on 4 December 2026, does not ship

The boss asked to complete the still not done part, so t12 ran.
Same method as t6, mean per-residue PLL of VH, one masked
position at a time, CPU only, fair-esm 2.0.0, torch 2.15.0+cpu,
venv /home/hatch/.venvs/v2cpu. Weights downloaded from the
fair-esm public files host: esm2_t12_35M_UR50D.pt, about 140 MB,
plus the contact regression file. Model load 8.3 seconds on the
first run, 1.6 seconds on the resume from cache.

The script was changed minimally so t12 could run without
touching the t6 files: experiments/esm2_pll.py now takes
--out-prefix (t12 writes esm2_t12_jain137.csv and
esm2_t12_jain2024.csv), --chunk-size (32 sequences per chunk,
smaller peak memory on a tight machine), and --resume (skips
sequences already in the partial CSV). Results are written to a
partial CSV after each chunk. experiments/esm2_analyse.py now
takes --prefix and --out, so the t12 analysis goes to
results/esm2_t12_analysis.json and the t6 analysis is untouched.

Time: about 2 hours 13 minutes of compute for both sets, about
44 seconds per sequence. Jain 137 finished 06:30 UTC, Jain 2024
finished 06:57 UTC on 4 December 2026. A runtime restart at
about 05:22 UTC killed the first process mid-chunk; the finished
first chunk of 32 sequences was already saved in the partial CSV,
and the run resumed with --resume, so no finished work was lost.
At this speed, screening 10,000 designs would take about 5 days
on this machine, so masked PLL is a research measurement, not a
screening tool, at either model size.

### Jain 137, n=137, good 54 of 137

PLL mean range: -2.101 to -1.755. Higher PLL than t6 across the
board, as expected from a bigger model, but that does not mean
it ranks better.

| assay | Spearman rho | p | good direction |
|---|---|---|---|
| HIC | -0.143 | 0.094 | negative is good, right direction, not significant |
| AC-SINS | 0.008 | 0.930 | negative is good, no signal |
| CSI-BLI | 0.041 | 0.637 | negative is good, no signal |
| SAS | -0.072 | 0.403 | negative is good, no signal |
| SGAC-SINS | 0.054 | 0.530 | positive is good, no signal |

AUC of PLL against good: 0.580. Better than v2 at 0.522, worse
than t6 at 0.629. The t6 HIC correlation, the only significant
per-assay correlation any v2 or v3 score had shown, is gone in
t12: rho -0.143, p 0.094.

Top 10 percent by PLL (n=14): 7 good, 50.0 percent, base rate
39.4 percent, enrichment 1.27x, binomial p 0.425, Wilson 95
percent CI 26.8 to 73.2 percent. Not significant.

### Jain 2024, n=43, good 10 of 43, held out by study, zero overlap with Jain 137

| assay | Spearman rho | p |
|---|---|---|
| HIC | -0.103 | 0.513 |
| AC-SINS | 0.023 | 0.882 |

AUC of PLL against good: 0.439, worse than random (0.50) and
worse than v2 (0.522), though better than t6 (0.361). Top 10
percent by PLL (n=4): 0 good, enrichment 0.00x, binomial p
0.580.

### Decision: do not ship ESM-2 t12 PLL as a score

The ship rule needs a win on both sets. T12 wins on Jain 137
AUC and loses on Jain 2024 AUC, exactly like t6, and it is
worse than t6 on Jain 137. A bigger model from the same family
did not reverse the held-out failure; it weakened the one
signal t6 had. The PLL values are kept in
results/esm2_t12_jain137.csv and results/esm2_t12_jain2024.csv,
and the analysis in results/esm2_t12_analysis.json. A test,
tests/test_esm2_t12.py, recomputes AUC, good counts, and top
10 percent from the CSVs and checks the t6 files are untouched.
The only open ESM-2 thread left is a cheaper method, a
single-pass score or an embedding based score, with the same
both-sets gate. No t12 numbers are hidden and none are claimed
beyond what is in the CSVs.

## DeepSP: ran, one descriptor ships

Full record in results/deepsp_v3.md and results/deepsp_v3.json.
Repo commit 86cd81dc22f003ff6dc0b0739f9a8c1a9727c953, MIT licence,
copyright 2024 Lailabcode. Separate venv /home/hatch/.venvs/deepsp,
Python 3.12.3, tensorflow 2.22.0, tf-keras 2.22.0, keras 3.15.1.
The pinned stack (TF 2.12.0, Python 3.11.5) cannot install here:
no Python 3.11 binary and no conda. One install failure on the way:
first TF install hit "No space left on device" because pip used the
512 MB tmpfs /tmp; fixed with TMPDIR on the big disk plus
--no-cache-dir. Numbering ran in the untouched /home/hatch/.venvs/v2cpu
(anarcii 2.0.8, torch 2.15.0+cpu).

Validation, all passed before any number was trusted:
- ANARCII port vs the repo ANARCI aligned CSVs: 0 mismatches in
  4352 positions (16 repo mAbs x 272), both chains.
- End-to-end reproduction of the repo published descriptors for the
  16 mAbs: TF/tf_keras max relative diff 1.2e-05, numpy max 2.0e-05
  (480 values). TF vs numpy on all Jain sets: max absolute diff
  0.01, the 6-significant-figure output rounding.
- Therapeutics full-length vs truncated: identical aligned strings
  on all 10; the run reproduces the repo adalimumab row exactly.

Time: about 45 minutes wall clock including install. Numbering:
repo16 15.9 s, therapeutics 17.7 s, Jain 137 53.0 s, Jain 2024
16.6 s. TF inference: repo16 22.5 s, therapeutics 8.6 s, Jain 137
10.2 s, Jain 2024 7.3 s. All 30 outputs finite on all three sets.

Headline, SAP_pos_CDR, lower is better: Jain 137 HIC rho 0.560
(p 1.2e-12), oriented AUC 0.706; Jain 2024 HIC rho 0.649
(p 2.5e-06), oriented AUC 0.745. Median on Jain 137: good 28.88,
not good 34.42. Also tracks SGAC-SINS in the expected direction
(rho -0.374, p 6.6e-06 on Jain 137). No AC-SINS signal. The
coordinator independently reran the stats script on the stored
CSVs and reproduced these numbers to full precision.

Ships: SAP_pos_CDR only, as a HIC risk axis, integrated as
src/v2/metrics/deepsp.py and covered by tests/test_deepsp.py,
which recomputes rho and AUC from the stored CSVs. Does not ship:
any SCM descriptor (failed replication on Jain 2024), the
3-descriptor combo (adds nothing over SAP_pos_CDR alone on Jain
2024), and no total score replacement.

## IgFold: not run, blocked before install

Full record in results/igfold_v3.md and results/igfold_v3.json.
PyPI metadata checked: igfold 1.0.1, needs antiberty, biopython, einops,
safetensors, torch>=2.0. Licence checked from the cloned LICENSE.md: JHU
Academic Software License Agreement, copyright 2022 Johns Hopkins
University, non-commercial use only. Commercial use needs a separate
written licence from Johns Hopkins Tech Ventures. A clean venv was created
at /home/hatch/.venvs/igfold, no packages installed into it. The clone
result failed an execution-risk check, and the check says not to run,
install, import, build, or test that content without the user saying to go
ahead in plain words. No install was attempted, no antibody was run, no
time per antibody was measured, no structure metric was computed. There
are no IgFold numbers, so the ship rule cannot pass. Ship: no.
Planned metric for a rerun, documented in igfold_v3.md: surface
hydrophobic patch area from predicted coordinates, largest connected patch
of exposed hydrophobic residues, lower is better.
What is needed to finish it: a plain-words go-ahead from the boss, then
install CPU torch and igfold 1.0.1, run one example antibody with a timeout
to measure time and memory, then decide on the full 10 and Jain 137.
RAM note: only about 566 MB was free when the attempt started, so the run
should be tried one antibody at a time in a quiet window.

Update, 3 Dec 2026 evening: a second attempt was made after the boss
said in plain words to complete everything. It hit the same
execution-risk check on its read-only checks and stopped again, with
nothing installed and nothing run. The block fired on the check
results themselves, not on an install step. So IgFold stays stopped
for a second time. It needs a fresh plain-words go-ahead that names
IgFold specifically before anyone tries it a third time.

## What this means for v3

DeepSP produced the first measured signal that replicates across
both Jain sets: SAP_pos_CDR for HIC, AUC 0.706 on Jain 137 and
0.745 on Jain 2024. It ships as a HIC risk axis only. ESM-2
produced a signal on Jain 137 (t6 AUC 0.629, HIC rho -0.214,
p 0.012) and a failure on Jain 2024 (AUC 0.361), so it does not
ship, and the bigger t12 model did not fix it: t12 gives AUC
0.580 on Jain 137 with no significant HIC correlation, and AUC
0.439 on Jain 2024, still worse than random. IgFold has no
measured result in v3 because it was stopped twice by
execution-risk checks, not by a technical failure. V2 stays the
shipped ranker, now with the DeepSP HIC axis available when a
descriptor is supplied.
