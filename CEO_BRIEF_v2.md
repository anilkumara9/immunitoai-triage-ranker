# Brief for Dr Aridni Shah, CEO, ImmunitoAI

From Akshay Kammar. Version 2 of the Antibody Triage Ranker, built
after an independent audit of version 1. The audit is in AUDIT.md
in the same repo. This brief starts with the result the audit forced
me to face, then says what changed and what did not.

## The result first

Version 2 still does not predict lab assays. On Jain 137, the total
score has an AUC of 0.522 against good antibodies, where 0.50 is
random. The new Pareto front is worse: front 1 holds 13 candidates
and only 4 are good, enrichment 0.78x, which is below random. On a
second, held-out set of 43 antibodies from a 2024 assessment, front
1 holds 7 candidates and 0 are good. The false negative rate is
79.6 percent: that share of good antibodies sits in the
"deprioritise" group. If your team dropped candidates on this
ranking, it would drop winners.

I am telling you that first because version 1 hid the same failure
behind a 1.37x enrichment number. Version 2 keeps the 1.37x, with
its p value of 0.216 next to it, and adds the numbers that show the
ranking does not work. Nothing in this brief asks you to trust the
ranking. It asks you to judge the tool on what it does honestly:
find CDRs, cut variable domains, compare to germlines, and flag
risks a human should read.

## What changed in v2

1. No more pass, warn, reject verdicts. The output is a Pareto
   front, seven separate axis scores, hard flags, and a triage
   action: make first, review flags first, later, or deprioritise.
   The action is a reading order, not a verdict. The benchmark
   proves it cannot be a verdict.
2. Charge is two axes now, not one subscore. On Jain 137, higher
   charge goes with lower HIC (rho -0.343, good) and higher
   AC-SINS (rho +0.211, bad). Version 1 averaged those two away.
   Version 2 shows both numbers on every row.
3. CDR-H3 is found in 137 of 137 Jain antibodies, up from 122.
   The finder now knows YFC and YFCA starts, LCG and FYC starts,
   and WGAG, WGPG, and WDQG ends, and it returns the earliest end
   motif instead of the first in list order.
4. The variable domain cut is exact on all 20 chains of 10 approved
   antibodies, error 0 residues. Version 1 cut heavy at 120 and
   light at 107, which was wrong by up to 7 residues. The new cut
   follows the framework 4 motif.
5. Humanness is a real axis now. Each chain is compared to 129
   human germline V genes from IMGT. The median identity on Jain
   is 84.9 percent, on Thera-SAbDab therapeutics 89.1 percent.
   Cetuximab, which is chimeric, scores 61.5 percent. That is a
   real germline comparison, not a made up score, and it is not
   presented as an immunogenicity proof.
6. Thresholds are real percentiles, computed from Jain 137 and
   recomputed on every benchmark run. Version 1 claimed a 5th to
   95th percentile method it never ran. The claim is gone.
7. Flags carry measured precision and recall. The best flag is
   methionine in CDR-H3: precision 0.667, recall 0.289. Hot
   windows over 8: precision 1.0, recall 0.048. High precision,
   low recall. A flag is a warning worth reading, not a screen.
8. The tool is modular now. Each metric is one module with one
   interface. A future engineer can add a metric without rewriting
   the ranker. There are working modules for target data (CD40,
   GITR, CXCR4 competitors), lab feedback (which flags predicted
   failure on past designs), and one page candidate cards.

## What did not change, and why it matters

The ranking still fails. The total score, the equal-weight total,
and the Pareto front all fail on both Jain sets. The aggregation
proxy still points the wrong way on AC-SINS. Solubility is still
an untested proxy. Liabilities still have no context. There is
still no structure, no binding prediction, and no ImmunitoAI
private data in the tool.

The honest reading is that sequence-only proxies are too weak to
rank developability, and the FLAb2 benchmark says the same about
most published models: 80 percent fail to reach significance. A
tool that pretends otherwise would cost you synthesis rounds. This
one tells you where it stands, and it is built so the next version
can plug in a real signal, such as DeepSP or a structure model,
without rewriting the ranker.

## The ask, unchanged from v1

The test that matters is one only you can run. Take 100 of your
past designs where you already know the lab result, good and bad,
and run this ranker on them blind. Then ask three questions:

1. Did the flagged candidates contain more real failures than the
   unflagged ones?
2. Did any real winner sit in "deprioritise", and why?
3. Which flag, if any, would have saved a synthesis round?

There is a lab feedback module in the repo that answers those
questions from a file of past designs and outcomes. If the answer
to the first question is no, drop the tool. If the answer is yes,
the next version should add a structure step and a learned
developability feature, and should be judged on your data, not on
Jain.

I am not asking for a job in this note. I am asking for that one
test. If you can share 100 past designs with their lab outcomes,
or let me run the ranker on them under your rules, I will report
back what it got right and what it got wrong, in the same plain
form as this brief.

Repo: Antibody Triage Ranker v2, with code, tests, data sources,
benchmark and this brief. Everything is reproducible from the
commands in the README. No private ImmunitoAI data was used.
