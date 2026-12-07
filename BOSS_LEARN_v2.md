# Boss Learn v2: how to explain this tool in a meeting

Read this twice before you talk to the CEO. Do not memorise it word
for word. Understand each line, then say it in your own words. If you
do not understand a line, stop and learn that line before the meeting.

## Your 30 second pitch

"ImmunitoAI designs thousands of antibodies per target, but making
them takes weeks and costs money. I built a triage ranker that reads
heavy and light chain sequences and ranks them by whether they look
like a drug that can be made, not whether they bind. Version 2 was
audited, and the audit showed the ranking does not predict lab
results, so I rebuilt it around Pareto fronts and flags instead of
one score. It is honest about that. I want to test it on 100 of your
past designs, blind, and report what it got wrong."

## What changed from v1, in plain words

Version 1 added five scores into one total and gave pass, warn, and
reject verdicts. The audit showed the total did not predict any lab
assay, the verdicts were incoherent, the thresholds were not real
percentiles, the variable domain cut was wrong, and CDR-H3 was
missed in 15 of 137 antibodies. Version 2 fixes the mechanics and
changes the output. It does not fix the prediction. Say that.

Pareto front: a candidate is on front 1 if no other candidate beats
it on every axis at once. Front 2 is the same after front 1 is
removed, and so on. A candidate can be front 1 because it wins on
one axis and loses on another. That is the point. A single total
score would have averaged the win and the loss away.

Triage action: front 1 with no flags means "make first". Front 1
with flags means "review flags first". Front 2 or 3 means "later".
Front 4 or later means "deprioritise". These are a reading order,
not verdicts. The benchmark shows "deprioritise" holds more good
antibodies than front 1, so never say a deprioritised candidate
will fail.

## The files, in plain words

- `src/metrics.py`: the maths, fixed. Charge, pI, windows, CDR-H3,
  liabilities. No machine learning here.
- `src/ranker.py`: the fixed v1 scoring. Real percentile flags,
  methionine counted by number, one asparagine never counted twice.
- `src/cli.py`: the hardened v1 command line tool. It skips bad
  candidates instead of aborting the run.
- `src/v2/metrics/`: one module per metric. Each has a run function
  that takes heavy and light sequences and returns a named value, a
  direction, and a reason. Add a metric by adding a module.
- `src/v2/pareto.py`: the Pareto sort. Pure Python, no library.
- `src/v2/flags.py`: hard flags from real Jain percentiles.
- `src/v2/ranker.py`: the v2 ranker. Assembles the axes, the fronts,
  the flags, and the triage actions.
- `src/v2/humanness.py`: germline identity search against 129 human
  germline genes.
- `src/v2/numbering.py`: ANARCII numbering when installed, motif
  fallback otherwise. The method is recorded per candidate.
- `src/v2/targets.py`: CD40, GITR, and CXCR4 competitor data.
- `src/v2/lab_feedback.py`: which flags predicted failure on past
  designs, with precision and recall.
- `src/v2/report.py`: one page candidate card per antibody.
- `src/v2/benchmark.py`: the benchmark. Run it, it writes
  results/benchmark_v2.md with real numbers.
- `data/build_dataset.py`: downloads the public data, checks it,
  writes data/manifest.json with a checksum per file.
- `data/build_germlines.py`: builds the 129 gene germline set from
  IMGT.
- `data/reference/human_germline_v.fasta`: the germline set.
- `data/reference/therasabdab.csv`: 1,133 therapeutic antibodies.
- `data/targets.csv`: CD40, GITR, CXCR4 competitors.
- `results/benchmark_v2.md`: full v2 benchmark numbers.
- `results/experiments_v2.md`: ANARCII, ESM-2, DeepSP, and IgFold
  install and run attempts, with what worked and what did not.

## How to run it live

```
python3 -m src.v2.cli examples/therapeutics.fasta -o results/ranked_v2.csv
python3 -m unittest discover -s tests -v
python3 -m src.v2.benchmark
```

First command ranks 10 approved drugs by Pareto front. Second runs
31 tests. Third runs the Jain benchmark and writes the report. All
three ran clean on 3 December 2026. If a command fails in the
meeting, say so, read the error, and do not pretend it worked.

## Every metric, in plain words

Antibody: a Y shaped protein that sticks to one target. Heavy chain
is the long arm, light chain is the short arm. The variable region,
VH and VL, is the tip that does the sticking. The constant region is
the stem, the same in most drugs.

FASTA: a text file for sequences. Each sequence starts with a line
like `>trastuzumab_H`, then the amino acid letters.

Amino acids: 20 letters. Each has a charge and a water liking.
Hydrophobic means water hating. Hydrophilic means water liking.

Net charge at pH 7.4: the total electric charge of the variable
region in blood, where pH is 7.4. Positive amino acids are K, R and
partly H. Negative are D and E. We add them up per chain, each chain
with its own ends, using pKa values, the same set Biopython uses.
Cysteine is left out because the conserved cysteines are joined in
disulfide bonds and carry no free charge. A charge near zero can mean
the protein clumps. A very high charge can mean it sticks to things
it should not.

pI: the pH where net charge is zero. Found by trying pH values until
the charge crosses zero. Jain antibodies have a median pI of 8.51.

Mean hydrophobicity: average Kyte-Doolittle score across the variable
region. Kyte-Doolittle gives each amino acid a number, I is 4.5,
R is -4.5. More positive means more water hating. Jain median is
-0.327.

Aggregation hot windows: slide a window of 5 amino acids across each
chain separately and take the mean hydrophobicity of each window.
Over 2.0 is a hotspot. Jain median is 3 hot windows across both
chains. More hotspots means more risk the protein clumps together
instead of staying separate in a vial. This is a homemade proxy, not
Aggrescan. On Jain it points the wrong way against AC-SINS, so say
that if asked.

CDR-H3: the third loop on the heavy chain, the most varied part, the
part that most decides what the antibody grabs. We find it between
conserved signposts, a cysteine motif on one side and a tryptophan
motif on the other. For trastuzumab it is SRWGGDGFYAMDY, 13 letters
long. Jain median is 12, 5th percentile 8, 95th percentile 18. Very
long or very short is flagged. It is found in 137 of 137 Jain
antibodies now. The other 0 get no score for this axis, not a middle
score.

Liabilities: weak spots in the sequence that can break or change
over time. NG and NS can deamidate. DG and DS can isomerise. DP can
break in acid. N followed by any letter except P, then S or T, can
gain a sugar. M can oxidise. We count them in the variable region
only, with positions, because the constant region is the same proven
sequence in almost every drug and counting it would punish everyone
equally. One asparagine is counted once even if it is both a motif
and a sugar site. Jain median is 2 motif liabilities, not counting M.

Humanness: how close the sequence is to the closest human germline
V gene, in percent. Germline genes are the inherited starting
sequences every human antibody is built from. We use 129 of them
from IMGT. Jain median is 84.9 percent. Approved therapeutics
median is 89.1 percent. Cetuximab is 61.5 percent because it is
chimeric, part mouse. A high score means the sequence looks human.
It does not prove it will not cause an immune reaction.

TAP: Therapeutic Antibody Profiler, a published method that compares
an antibody to known therapeutic antibodies and flags outliers. Real
TAP needs a 3D structure for surface patches. We do the same idea
with sequence only, so we call it TAP style and say clearly it is
not TAP.

## The score, in plain words

Seven axes, each reported on its own. The Pareto sort uses three:
hot windows, liabilities, and absolute charge (the AC-SINS
direction). The other four are shown on every row and used for
flags. Why three and not seven: with seven axes, 123 of 137 Jain
antibodies land on front 1, which is no ranking at all. With three,
13 land on front 1. That number is measured, not chosen.

The total score is kept only as a secondary sort. Weights:
aggregation 30, solubility 25, liabilities 20, charge 15, CDR-H3
10. Those weights are arbitrary. Equal weights give almost the same
ranking: correlation 0.954, top 13 overlap 10 of 13. Never present
the total as the ranking.

Hard flags: hot windows over 8, mean hydrophobicity over -0.198,
motif liabilities over 6, charge outside -3.29 to 5.65, pI outside
5.25 to 9.56, CDR-H3 outside 8 to 18, methionine in CDR-H3. Those
cuts are real Jain percentiles, not round numbers. A flag means
read it before making the candidate. It never drops a candidate.

Example: durvalumab is front 1, make first. It has 2 hot windows,
6 liabilities, charge 0.58, CDR-H3 14, humanness 97.9 percent.
Nivolumab is front 4, deprioritise. Its CDR-H3 is 6 residues, below
the clinical range. Nivolumab is an approved drug, so that action
is a reading order, not a verdict. Say that example if asked.

## The benchmark, in plain words

Jain et al. 2017 tested 137 antibodies that had reached phase 2
trials or approval. They measured 12 things in the lab. We used
five: HIC, AC-SINS, CSI-BLI, stability slope, and SGAC-SINS.

HIC: how long the antibody sticks to a hydrophobic column. Longer
means more hydrophobic, worse. Good is under 10 minutes.
AC-SINS: how much the antibody sticks to itself. Higher means more
self sticking, worse. Good is under 5 nm.
CSI-BLI, SAS: other measures of sticking and stability. Lower is
better.
SGAC-SINS: how much salt it takes before it clumps. Higher is better.

Good was defined before scoring as HIC under 10 AND AC-SINS under 5.
That is 54 good out of 137.

Result: top 10 percent by total score holds 7 good out of 13.
Random would hold about 5. Enrichment 1.37x, p 0.216, not
significant. Front 1 holds 4 good out of 13. Enrichment 0.78x,
worse than random. The total score AUC is 0.522, front rank AUC
is 0.574, random is 0.50. Correlation with each assay is near zero,
none significant. That means the ranking does not predict lab
results. Say that first if asked. Do not hide it behind the 1.37x.

Second test: 43 antibodies from a 2024 assessment, no overlap with
Jain 137. Top 10 percent holds 0 good out of 4. Front 1 holds 0
good out of 7. The ranking does not generalise.

The one real signal: charge. Higher absolute charge goes with lower
HIC, rho -0.343, and higher AC-SINS, rho +0.211. Charge helps one
test and hurts the other. That is why it is two axes now.

Flags: methionine in CDR-H3 catches 24 of 83 failures on Jain with
precision 0.667. Hot windows over 8 catches 4 of 83 with precision
1.0. Flags are warnings worth reading, not screens.

## Likely CEO questions, with short answers

Q: Does it predict binding?
A: No. It never tries to. It only asks if the molecule looks makeable
if it binds.

Q: Why is the enrichment only 1.37x, and why is front 1 worse?
A: Because sequence only proxies are weak. The correlations are near
zero. Front 1 selects for low charge, and low charge goes with worse
HIC, so front 1 holds fewer good antibodies than random. That is
what the benchmark says, and I am not hiding it.

Q: Why should we care if it cannot predict HIC?
A: Because it still finds CDRs, cuts variable domains exactly,
measures humanness against real germlines, and flags risks with
measured precision. Those are worth having before synthesis, as
long as nobody uses it to drop a candidate. The test that matters
is on your past designs, not on Jain.

Q: Why no machine learning?
A: Because 137 labelled antibodies is too small to train on, and a
model trained on them would likely memorise them. Rule based scores
with shown weights are honest at this size. FLAb2 found 80 percent
of published models fail to reach significance on developability,
so a model would not fix this on its own.

Q: Why is nivolumab deprioritised? It is an approved drug.
A: Its CDR-H3 is 6 residues, below the clinical range, and its axes
are dominated by other candidates. That is a real property, but it
is not a verdict. Approved drugs can sit on front 4. The action is
a reading order.

Q: What is version 3?
A: A structure step for the shortlist, a learned developability
feature such as DeepSP if it shows signal on a held-out set, and a
retest on your blind data. Only after the blind test shows version
2 is worth building on.

Q: How long did this take, and who wrote the code?
A: Version 2 took one day, built by my agent Juno under my
direction, after an audit of version 1. I am learning Python and
git now, so I can explain every metric and every file, but I did
not hand type every line. Say that plainly if asked. Do not claim
you wrote code you cannot explain.

## What NOT to say

- Do not say it predicts binding, affinity, or clinical success.
- Do not say 1.37x without also saying the p value is 0.216 and
  the front 1 enrichment is 0.78x.
- Do not say it is TAP. Say TAP style, sequence only.
- Do not say a deprioritised candidate will fail. 45.7 percent of
  them are good on Jain.
- Do not invent a number you do not have. If you do not know, say
  "I do not know, I will check the code and come back."
- Do not offer to build a full AbInitio clone. That is their platform,
  years of work, and a wet lab. This tool is a filter, nothing more.
