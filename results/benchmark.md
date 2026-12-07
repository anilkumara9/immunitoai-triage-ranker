# Benchmark results

Run on 3 December 2026 with `python3 -m src.benchmark`.
Command and full output are in the run log at the end of this file.
Weights were fixed before the benchmark ran. Nothing was fitted to
Jain data.

## Data

137 clinical-stage antibodies from Jain et al. 2017, with five measured
assays: HIC retention time, AC-SINS, CSI-BLI, accelerated stability
slope (SAS) and SGAC-SINS. Lower is better for HIC, AC-SINS, CSI-BLI
and SAS. Higher is better for SGAC-SINS.

Good was defined before scoring: HIC under 10 minutes AND AC-SINS
under 5 nm. That gives 54 good out of 137 (39.4 percent).

## Headline result

Top 10 percent by ranker score (13 antibodies) holds 7 good antibodies
(53.8 percent). Random top 10 percent would hold 39.4 percent good.
Enrichment is 1.37x over random.

Mean total score: good 82.4, not good 80.5. The gap is small.

Verdicts on the 137: pass 101, warn 31, reject 5.
Good rate by verdict: pass 43.6 percent (44 of 101), warn 29.0 percent
(9 of 31), reject 20.0 percent (1 of 5). The order is right, the gap is
small.

## Correlation with each measured assay (Spearman)

| assay | rho | p | what good looks like |
|---|---|---|---|
| HIC | 0.010 | 0.91 | negative is good |
| AC-SINS | 0.032 | 0.71 | negative is good |
| CSI-BLI | 0.076 | 0.38 | negative is good |
| SAS | -0.042 | 0.62 | negative is good |
| SGAC-SINS | 0.066 | 0.45 | positive is good |

Plain reading: the total score does not predict any single assay.
Every correlation is near zero and none is significant. This is the
most important result in this file. Do not quote the 1.37x enrichment
without quoting this.

## Similarity split

Antibodies were grouped greedily by VH identity over 90 percent.
That gives 135 groups out of 137, so almost every antibody is its own
group and the split is close to a random split. HIC correlation was
-0.119 in half A (n=69) and +0.157 in half B (n=68). The sign flips
between halves. The total score has no stable signal on HIC.

## Exploratory diagnostic (not a benchmark, do not refit on this)

One metric at a time, against the two main assays:

- Fv net charge vs HIC: rho -0.291, p 0.0006. Higher charge, lower HIC.
- Fv net charge vs AC-SINS: rho +0.325, p 0.0001. Higher charge, higher AC-SINS.
- Fv pI shows the same pattern: vs HIC rho -0.314, vs AC-SINS rho +0.319.
- CDR-H3 length vs HIC: rho +0.243, p 0.007. Longer CDR-H3, higher HIC.
- Aggregation hot windows vs AC-SINS: rho -0.177, p 0.039. Weak and in
  the unexpected direction, likely noise after testing many metrics.

The charge result is the useful one. Charge helps one assay and hurts
the other. That is a real trade-off, and it is why a single total score
that rewards charge in one place and punishes it in another washes out.
v2 should report charge as a trade-off to a human, not hide it inside
one number. These diagnostic numbers were computed after the benchmark
and were NOT used to change any weight. Changing weights now to chase
them would be fitting to the test set.

## Examples sanity check

10 approved therapeutic antibodies from KEGG, ranked with
`python3 -m src.cli examples/therapeutics.fasta -o examples/ranked_output.csv`:

8 pass, 2 warn, 0 reject. Top is pembrolizumab (90), then durvalumab
(88), atezolizumab (87), trastuzumab (86). The two warns are
cemiplimab (62, low solubility proxy) and cetuximab (61, 9 aggregation
hot windows). Cetuximab is a chimeric antibody, so a warn there is
plausible, but this is not proof the ranker detected a real defect.
It only shows approved drugs mostly pass, which is the minimum a
triage tool must do.

## What this means

v1 is a coarse filter, not a predictor. It is safe to use to order
work: look at the rejects first, check the flags, and do not trust the
exact order in the middle. It is not safe to use to claim a candidate
will pass HIC or AC-SINS, or to drop a candidate on score alone.
Any candidate with a good reason to bind should still be looked at by
a human, whatever its score.

## Run log

```
$ python3 -m src.benchmark
Jain antibodies: 137
similarity groups at 90 percent VH identity: 135
HIC: Spearman rho 0.010, p 0.9063 (negative is good)
ACSINS: Spearman rho 0.032, p 0.7145 (negative is good)
CSIBLI: Spearman rho 0.076, p 0.3764 (negative is good)
SAS: Spearman rho -0.042, p 0.6221 (negative is good)
SGACSINS: Spearman rho 0.066, p 0.445 (positive is good)
good overall: 54/137 (39.4 percent)
top 10 percent (n=13): 7 good (53.8 percent), random expectation 39.4 percent
enrichment: 1.37x over random
mean score, good: 82.4; mean score, not good: 80.5
verdicts on Jain 137: {'pass': 101, 'warn': 31, 'reject': 5}
group half A: n=69, HIC Spearman rho -0.119
group half B: n=68, HIC Spearman rho 0.157
```
