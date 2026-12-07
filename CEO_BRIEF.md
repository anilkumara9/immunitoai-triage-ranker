# Brief for Dr Aridni Shah, CEO, ImmunitoAI

From Akshay Kammar. One tool, built in 3 days, to help with one problem
you have named yourself: choosing which designs are worth making.

## The problem

AbInitio can design thousands of antibodies per target. Making them
is the slow and expensive part. A few sequences take about a week to
synthesise. A library takes 6 to 8 weeks. Your team has said the goal
is to test very few candidates after the platform improves.

A binder is not a drug. A design can bind and still clump, fall apart,
or carry chemical weak points that show up late. The choice that
matters is not which design binds best on a computer. It is which
design is worth spending synthesis time on first.

## What I built

An Antibody Triage Ranker, version 1. It takes heavy and light chain
sequences in FASTA format and returns a ranked CSV. Each candidate
gets a score from 0 to 100, a verdict of pass, warn or reject, and one
line giving the reason. Every score can be traced back to a metric.
There is no hidden model.

It scores five things, all from sequence only:

1. Aggregation risk, from hydrophobic windows in the variable region.
2. Solubility proxy, from mean hydrophobicity and net charge.
3. Chemical liabilities, like NG deamidation, DG isomerisation, and
   methionine oxidation, with positions.
4. Net charge at pH 7.4 and pI, compared to clinical antibodies.
5. CDR-H3 length, compared to clinical antibodies.

Weights are fixed and shown in the code: aggregation 30, solubility
25, liabilities 20, charge 15, CDR-H3 10. Thresholds come from the
Jain 137 clinical antibodies, the set of antibodies that actually
reached the clinic. That follows the TAP idea of comparing to known
therapeutics, in sequence form.

## What it does NOT do

It does not predict binding. It does not predict affinity. It does not
use structure, docking, or your private data. It was not trained on
your designs, because I do not have them and did not ask for them.
Anyone who claims a sequence-only tool predicts binding from a few
days of work is selling a demo. This is not that.

Humanness is left out on purpose. A real score needs a germline
comparison. A quick percent identity would have looked precise and
meant little, so it is listed as future work instead.

## Benchmark, with the weak result included

Tested on Jain et al. 2017, 137 clinical antibodies with five measured
lab assays. Good was defined before scoring as HIC under 10 minutes
and AC-SINS under 5 nm, which is 54 good out of 137.

Top 10 percent by ranker holds 7 good out of 13, against 39.4 percent
good at random. Enrichment is 1.37x. Mean score is 82.4 for good and
80.5 for not good.

The total score does not predict any single assay. Spearman
correlation is 0.010 for HIC, 0.032 for AC-SINS, 0.076 for CSI-BLI,
-0.042 for stability slope, and 0.066 for SGAC-SINS. None is
significant. I am including that plainly because it is the most
important result. Version 1 is a coarse filter that flags the worst
candidates, not a predictor of lab results.

One finding is worth your time. Fv net charge correlates with HIC at
-0.291 and with AC-SINS at +0.325. Charge helps one assay and hurts
the other. That trade-off should be shown to a human, not hidden
inside one number. That is a version 2 change, not a weight tweak
made after seeing the data.

As a sanity check, 10 approved antibodies from KEGG were ranked.
Eight pass and two warn. Pembrolizumab is top at 90. Cetuximab warns
at 61 with 9 aggregation hot windows. That is plausible for a
chimeric antibody, but it is not proof the tool found a real defect.

## What to test next, on your past designs

If this is useful at all, the test that matters is one only you can
run. Take 100 of your past designs where you already know the lab
result, good and bad, and run this ranker on them blind. Then ask
three questions:

1. Did the rejects contain more real failures than the passes?
2. Did any real winner score low, and why?
3. Which flag, if any, would have saved a synthesis round?

If the answer to the first question is no, drop the tool. If the
answer is yes, the next version should add structure based TAP style
scores and ANARCI numbering, and should report charge as a trade-off
rather than a single score.

## Ask

I am not asking for a job in this note. I am asking for that one
test. If you can share 100 past designs with their lab outcomes, or
let me run the ranker on them under your rules, I will report back
what it got right and what it got wrong, in the same plain form as
this brief. If the tool is not useful, I would rather hear that from
your lab data than from my own benchmark.

Repo: Antibody Triage Ranker v1, with code, tests, data sources,
benchmark and this brief. Everything is reproducible from the
commands in the README. No private ImmunitoAI data was used.
