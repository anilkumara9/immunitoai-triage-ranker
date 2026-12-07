# Boss learn guide, version 3

Read this before you talk to anyone about v3. It is written so you can
explain every part in your own words. If you cannot explain a part,
do not present that part. Start with LEARN_PACK.md, it is the full learn pack with a self quiz.

## What v3 is, in one line

Version 3 tried three new ideas, measured all of them honestly, and
ships exactly one: DeepSP SAP_pos_CDR, as a HIC risk axis only.
Version 2 stays the tool you show people, now with that axis added.

## The three ideas, in plain words

### 1. ESM-2 pseudo-log-likelihood, the one that ran

ESM-2 is a language model trained on millions of protein sequences.
It has learned what a natural protein sequence looks like. The test
asks it, residue by residue, how surprised it is by each amino acid
in your antibody. Hide one residue, ask the model what it expects
there, compare with what is really there. Do that for every position
and average the result. That average is the pseudo-log-likelihood,
or PLL. A higher PLL means the sequence looks more natural.

Why it might help: a natural looking antibody should be less likely
to clump or fall apart. That is a guess, and v3 tested the guess.

What happened: on Jain 137, PLL gives an AUC of 0.629, better than
version 2 at 0.522, and its correlation with HIC is -0.214 with a p
value of 0.012. HIC measures how sticky an antibody is, lower is
better, so a negative correlation is the right direction. That is
the best signal this project has measured so far.

Then the same score was run on Jain 2024, 43 antibodies from a
later assessment, with zero overlap with Jain 137. There the AUC
is 0.361, worse than random, and the top 10 percent holds 0 good
out of 4. The signal did not replicate, so PLL does not ship.

Cost: about 12 seconds per sequence on CPU, 27 minutes for Jain 137
and 9 minutes for Jain 2024. Screening 10,000 designs this way
would take about 33 hours on this machine.

The bigger model, esm2_t12_35M, ran on 4 December 2026, about
2 hours 13 minutes for both sets, and it also failed. AUC 0.580
on Jain 137 and 0.439 on Jain 2024, worse than random there.
Its HIC correlation was -0.143 on Jain 137, p 0.094, not
significant, so even the one signal the small model had is gone
in the bigger one. A bigger model from the same family did not
fix the held-out failure. The only ESM-2 thread left is a
cheaper method, a single-pass score instead of masking every
position, with the same both-sets test.

### 2. DeepSP, ran, one descriptor ships

DeepSP is a published tool that predicts 30 surface descriptors
from sequence, trained on 20,530 antibodies. It ran in a separate
venv with TensorFlow 2.22.0, and the alignment step was ported to
ANARCII and validated with 0 mismatches in 4352 positions against
the repo alignment. The repo published descriptors were reproduced
to a max relative diff of 1.2e-05.

One descriptor ships: SAP_pos_CDR, lower is better. On Jain 137
its correlation with HIC is 0.560 with a p value of 1.2e-12, and
its oriented AUC is 0.706. On Jain 2024 its correlation with HIC
is 0.649 with a p value of 2.5e-06, and its oriented AUC is 0.745.
Median on Jain 137: good 28.88, not good 34.42. It is a HIC axis
only: against AC-SINS it gives 0.064 on Jain 137 and 0.166 on Jain
2024, neither significant. The other 29 descriptors do not ship.
The SCM set looked good on Jain 137 and failed on Jain 2024.
The 3-descriptor combo passes numerically but adds nothing over
SAP_pos_CDR alone on Jain 2024, so it does not ship either.

It is integrated as src/v2/metrics/deepsp.py. It reads a descriptor
value supplied in ctx, so the ranker itself stays free of
TensorFlow. A test in tests/test_deepsp.py recomputes its rho and
AUC from the stored CSVs on both sets.

### 3. IgFold, not run

IgFold predicts antibody structure from sequence. The idea was to
measure a surface hydrophobic patch from the predicted shape and
check whether that patch correlates with the Jain assays. It was
not run. The clone failed the same execution-risk check, so no
install was attempted and no antibody was predicted. Its licence
was checked before the stop: Johns Hopkins Academic Software
License, non-commercial use only. Commercial use needs a separate
written licence. A clean venv exists at /home/hatch/.venvs/igfold
with nothing installed in it. If the boss gives a plain-words
go-ahead, the next steps are installing CPU torch and igfold,
running one example antibody with a timeout to measure time and
memory, then deciding on the full 10 and Jain 137.

## The interface, in plain words

One command, five things it can do. All from the repo root.

```
python3 -m src.cli --help
```

### rank: rank a FASTA file

```
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_v2.csv
```

How to explain it: give it a file of heavy and light chain
sequences, it writes a CSV with one row per antibody, sorted by
Pareto front, with all axes, flags, and the triage action. Bad
sequences are skipped and listed in an errors file, the rest are
still ranked. It does not predict binding and it does not drop a
candidate, it orders reading and flags risks.

Add `--deepsp results/deepsp_therapeutics.csv` to add the DeepSP
axis. How to explain it: the file carries the SAP_pos_CDR value
for each antibody, measured earlier by the DeepSP step. The value
appears as its own column, and over 34.42 it adds the flag
"high DeepSP SAP_pos_CDR (HIC risk)". It is HIC only, it never
goes into the total score, and without the file the ranker works
exactly as v2 did and says the axis is absent.

### benchmark: rerun the benchmark

```
python3 -m src.cli benchmark
```

How to explain it: it recomputes the v2 benchmark on the Jain
sets and rewrites results/benchmark_v2.md, recording which
config was used. If the DeepSP descriptor CSVs are present it
appends the SAP_pos_CDR stats for both Jain sets.

### feedback: score past designs with known lab outcomes

```
python3 -m src.cli feedback past_designs.csv -o results/feedback.json --format json
```

How to explain it: give it a CSV of your own past designs with
their heavy and light chains and whether each passed or failed in
the lab. It reports, for every flag, how often flagged designs
really failed (precision) and how many of the failures the flag
caught (recall), plus the false negative rate. This is the test
the CEO brief asks for: 100 of her past designs, blind. The
feedback command is the honest part of the tool: it measures
whether the flags were right, on her data, instead of asking
her to trust them.

### cards: one Markdown card per antibody

```
python3 -m src.cli cards examples/therapeutics.fasta -o results/cards
```

How to explain it: it writes a short plain text card for each
antibody with all axes, flags, and reasons, so a scientist can
read one candidate without opening a spreadsheet.

### targets: the competitor table

```
python3 -m src.cli targets
python3 -m src.cli targets --target CD40
```

How to explain it: it prints the CD40, GITR, and CXCR4
competitor table from data/targets.csv, with status as a snapshot
from 3 Dec 2026. It prints the table and nothing else.

### config.json

Every threshold, weight, and file path lives in config.json at
the repo root. The ranker reads it. The benchmark records which
config was used. There is no hidden default that differs from
the file: src/config.py holds the same values for use only when
config.json is missing, and a test checks the two match.

## What to say if she asks

Q: Did version 3 fix the ranking?
A: Not the whole ranking. One new axis, DeepSP SAP_pos_CDR,
predicts HIC on both sets, AUC 0.706 and 0.745, and it ships as
a HIC risk axis only. The total score and the Pareto front still
do not predict lab results on their own.

Q: What is the ESM-2 result, exactly?
A: Small model, t6: AUC 0.629 on Jain 137, HIC correlation
-0.214, p 0.012. AUC 0.361 on Jain 2024. Top 10 percent holds
0 good out of 4 there. Bigger model, t12: AUC 0.580 on Jain
137, HIC correlation -0.143, p 0.094, not significant. AUC
0.439 on Jain 2024, still worse than random. Top 10 percent
holds 0 good out of 4 there too. Neither replicated, so both
are leads, not scores.

Q: What is the DeepSP result, exactly?
A: SAP_pos_CDR, HIC correlation 0.560 on Jain 137 and 0.649 on
Jain 2024, both highly significant, oriented AUC 0.706 and 0.745.
Median good 28.88, not good 34.42 on Jain 137. HIC only, no
AC-SINS signal. The other 29 descriptors did not replicate.

Q: Why should I trust a tool that keeps failing its own benchmark?
A: Because the benchmark is the point. Every version reports the
failure in the brief itself, with the numbers, instead of hiding
behind the one set where it worked. The tool is honest about
being a flag reader, not a predictor.

Q: What would actually fix it?
A: A signal measured on your own past designs, good and bad,
instead of public clinical survivors. Or a learned feature like
DeepSP that is judged on both Jain sets and then on your data.
DeepSP is the first such feature to pass both sets, for HIC.
That is the v4 plan in FUTURE_ROADMAP.md.

Q: What did version 3 cost?
A: About 36 minutes of ESM-2 t6 compute for both Jain sets,
about 2 hours 13 minutes for the t12 run, plus about 45
minutes for DeepSP including install. No money spent, no
private data used.

## Files to know

- config.json: thresholds, weights, and file paths for the whole tool.
- src/cli.py: the unified interface, five subcommands.
- src/config.py: loads config.json.
- results/deepsp_therapeutics.csv: DeepSP descriptors for the 10 KEGG examples.
- results/ranked_deepsp.csv: the 10 examples ranked with the DeepSP axis.
- results/benchmark_v3.md: the v3 numbers and verdict.
- results/experiments_v3.md: how each experiment ran, or why it stopped.
- results/esm2_jain137.csv and results/esm2_jain2024.csv: the t6 PLL values.
- results/esm2_t12_jain137.csv and results/esm2_t12_jain2024.csv: the t12 PLL values.
- results/esm2_t12_analysis.json: the t12 numbers, checked by tests/test_esm2_t12.py.
- results/deepsp_jain137.csv and results/deepsp_jain2024.csv: the DeepSP descriptors.
- results/deepsp_v3.md and results/igfold_v3.md: the DeepSP record and the blocked IgFold attempt.
- CEO_BRIEF_v3.md: the brief you would send her.
- FUTURE_ROADMAP.md: the v4 plan, updated for v3.

## The 30 second line

"Version 3 tried three new ideas. DeepSP gave us one real axis:
SAP_pos_CDR predicts HIC on both test sets, AUC 0.706 and 0.745,
so it ships as a HIC risk axis only. ESM-2, both the small and
the bigger model, worked on 137 antibodies and failed on the 43
held-out ones, so neither ships. IgFold was stopped twice by
safety checks before it ran.
The test that matters is still the one only you can run: 100 of
your past designs, blind, and we report what the tool got wrong."
