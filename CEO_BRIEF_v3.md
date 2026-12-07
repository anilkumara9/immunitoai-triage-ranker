# Brief for Dr Aridni Shah, CEO, ImmunitoAI

From Akshay Kammar. Version 3 of the Antibody Triage Ranker. Version 2
was audited and rebuilt around Pareto fronts and flags. Version 3 tried
to fix the one thing version 2 could not do: predict lab results. This
brief starts with the result, then says what was tried and what is next.

## The result first

Version 3 ships one new signal, and it is not the one I expected.

DeepSP SAP_pos_CDR, a learned surface descriptor, predicts HIC
retention on both test sets. On 137 clinical antibodies it gives an
oriented AUC of 0.706, and on a second held-out set of 43 antibodies
it gives 0.745, where 0.50 is random and version 2 scores 0.522.
Its correlation with HIC is 0.560 on the first set and 0.649 on the
second, both highly significant. It ships as a HIC risk axis only:
it does not predict AC-SINS, and it does not say if a candidate is
good or bad on its own.

The ESM-2 signal I measured earlier did not replicate. On 137
antibodies it gives an AUC of 0.629, on the held-out 43 it gives
0.361, worse than random, so it does not ship. IgFold did not run
at all, stopped twice by safety checks in this environment, so
there are no numbers from it and nothing to claim. Its licence is
non-commercial only under Johns Hopkins, and it must not be used
in a commercial product without a separate written licence.

## What version 3 tried, in plain words

1. DeepSP. A published tool that predicts 30 surface descriptors
   from sequence. It ran, and one descriptor, SAP_pos_CDR, predicts
   HIC on both sets. It ships as a HIC risk axis. The other 29
   descriptors did not replicate, including the SCM set that looked
   good on the first set only, so they do not ship.
2. ESM-2 pseudo-log-likelihood. For each antibody, the model is asked
   how natural each residue looks in context, one masked position at a
   time. On Jain 137 it partly works for HIC. On Jain 2024 it
   fails. It costs about 12 seconds per sequence on CPU, so screening
   10,000 designs this way would take about 33 hours here. It does
   not ship.
3. IgFold. A published tool that predicts antibody structure from
   sequence, so a surface hydrophobic patch could be measured from
   the predicted shape. Not run. Blocked twice by safety checks, as
   above.

## What version 3 changes for you

Version 2 stays the shipped ranker, now with one real HIC axis
added. SAP_pos_CDR is available when a DeepSP descriptor is
supplied, and it is covered by a test that recomputes its numbers
from the stored data. The ranker still does not predict AC-SINS
or good vs bad on its own, and it must still never be used to drop
a candidate. The ESM-2 values are kept in the repo so the 36
minutes of compute is not wasted.

## The ask, unchanged

The test that matters is one only you can run. Take 100 of your past
designs where you already know the lab result, good and bad, and run
this ranker on them blind. Then ask three questions:

1. Did the flagged candidates contain more real failures than the
   unflagged ones?
2. Did any real winner sit in "deprioritise", and why?
3. Which flag, if any, would have saved a synthesis round?

There is a lab feedback command in the repo that answers those
questions from a file of past designs and outcomes:
python3 -m src.cli feedback past_designs.csv -o results/feedback.json --format json.
It reports per-flag precision and recall and the false negative
rate. If the answer to
the first question is no, drop the tool. If the answer is yes, the
next version should add a learned developability feature that has
been judged on your data, not on Jain.

I am not asking for a job in this note. I am asking for that one
test. If you can share 100 past designs with their lab outcomes,
or let me run the ranker on them under your rules, I will report
back what it got right and what it got wrong, in the same plain
form as this brief.

Repo: Antibody Triage Ranker v3, with code, tests, data sources,
benchmark and this brief. Everything is reproducible from the
commands in the README. No private ImmunitoAI data was used.
No binding prediction is claimed anywhere in it.
