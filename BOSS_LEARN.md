# Boss Learn: how to explain this tool in a meeting

Read this twice before you talk to the CEO. Do not memorise it word
for word. Understand each line, then say it in your own words. If you
do not understand a line, stop and learn that line before the meeting.

## Your 30 second pitch

"ImmunitoAI designs thousands of antibodies per target, but making
them takes weeks and costs money. I built a triage ranker that reads
heavy and light chain sequences and ranks them by whether they look
like a drug that can be made, not whether they bind. It is tested on
137 real clinical antibodies. It is a coarse filter, not a predictor,
and the benchmark shows that plainly. I want to test it on 100 of
your past designs, blind, and report what it got wrong."

## The files, in plain words

- `src/metrics.py`: the maths. Charge, pI, hydrophobicity, hot
  windows, CDR-H3, liabilities. No machine learning here.
- `src/ranker.py`: the scoring. Five subscores, weights, verdicts,
  and the FASTA reader that pairs heavy and light chains.
- `src/cli.py`: the command line tool. It reads a FASTA file and
  writes a ranked CSV.
- `src/benchmark.py`: the test on Jain 137. It prints correlations
  and enrichment.
- `tests/test_ranker.py`: 9 tests. They check charge sign, pI range,
  hot windows, CDR-H3 on trastuzumab, liabilities, and pairing.
- `data/raw/`: five Jain CSV files, 137 rows each, from the FLAb
  project on GitHub. Merged on heavy plus light sequence.
- `data/SOURCES.md`: where every dataset came from, and what we
  could not get.
- `examples/therapeutics.fasta`: 10 approved antibodies from KEGG.
- `examples/ranked_output.csv`: the ranked output for those 10.
- `results/benchmark.md`: full benchmark numbers, including the weak
  result.
- `CEO_BRIEF.md`: the two page brief for Dr Shah.
- `README.md`: install, run, methods, limits.

## How to run it live

```
python3 -m src.cli examples/therapeutics.fasta -o examples/ranked_output.csv
python3 -m unittest discover -s tests -v
python3 -m src.benchmark
```

First command ranks 10 approved drugs. Second runs 9 tests. Third
runs the Jain benchmark. All three ran clean on 3 December 2026.
If a command fails in the meeting, say so, read the error, and do not
pretend it worked.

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
partly H. Negative are D and E. We add them up with a standard
formula using pKa values, the same set Biopython uses. A charge near
zero can mean the protein clumps. A very high charge can mean it
sticks to things it should not.

pI: the pH where net charge is zero. Found by trying pH values until
the charge crosses zero. Jain antibodies have a median pI of 8.01.

Mean hydrophobicity: average Kyte-Doolittle score across the variable
region. Kyte-Doolittle gives each amino acid a number, I is 4.5,
R is -4.5. More positive means more water hating. Jain median is
-0.33. Our solubility score gives 100 if the mean is under -0.40,
85 if under -0.30, 65 if under -0.20, else 40.

Aggregation hot windows: slide a window of 5 amino acids across the
variable region and take the mean hydrophobicity of each window.
Over 2.0 is a hotspot. Jain median is 3 hot windows. More hotspots
means more risk the protein clumps together instead of staying
separate in a vial.

CDR-H3: the third loop on the heavy chain, the most varied part, the
part that most decides what the antibody grabs. We find it between
two conserved signposts, YYC on one side and WGQ or WGR on the
other. For trastuzumab it is SRWGGDGFYAMDY, 13 letters long. Jain
median is 12, 5th percentile 8, 95th percentile 18. Very long or
very short is flagged. It was found in 122 of 137 Jain antibodies.
The other 15 get a middle score and a flag, not a guessed length.

Liabilities: weak spots in the sequence that can break or change
over time. NG and NS can deamidate. DG and DS can isomerise. DP can
break in acid. N followed by any letter except P, then S or T, can
gain a sugar. M can oxidise. We count them in the variable region
only, with positions, because the constant region is the same proven
sequence in almost every drug and counting it would punish everyone
equally. Jain median is 2 motif liabilities, not counting M.

TAP: Therapeutic Antibody Profiler, a published method that compares
an antibody to known therapeutic antibodies and flags outliers. Real
TAP needs a 3D structure for surface patches. We do the same idea
with sequence only, so we call it TAP style and say clearly it is
not TAP.

## The score, in plain words

Five subscores, each 0 to 100. Weights: aggregation 30, solubility
25, liabilities 20, charge 15, CDR-H3 10. Total is the weighted
average, rounded to a whole number.

Verdict: pass is 70 or more with no red flag. Reject is under 50,
or 2 or more red flags. Warn is the rest. A red flag is one of:
9 or more hot windows, a window over 3.5, solubility score 40 or
less, 7 or more motif liabilities, charge 8 or more in size, or a
CDR-H3 length of 21 or more, or 4 or less.

Example: pembrolizumab scores 90 and passes. It has 2 hot windows,
2 motif liabilities, CDR-H3 13, charge 1.4. Cetuximab scores 61
and warns. It has 9 hot windows and 6 motif liabilities.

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

Result: top 10 percent by our score holds 7 good out of 13. Random
would hold about 5. Enrichment 1.37x. Mean score good 82.4, not good
80.5. Correlation with each assay is near zero, none significant.
That means the total score does not predict lab results. Say that
first if asked. Do not hide it behind the 1.37x.

The one real signal: charge. Higher charge goes with lower HIC,
rho -0.291, and higher AC-SINS, rho +0.325. Charge helps one test
and hurts the other. That is why one total score washes out.

## Likely CEO questions, with short answers

Q: Does it predict binding?
A: No. It never tries to. It only asks if the molecule looks makeable
if it binds.

Q: Why is the enrichment only 1.37x?
A: Because sequence only proxies are weak. The correlations are near
zero. It is a coarse filter, not a predictor. That is what the
benchmark says, and I am not hiding it.

Q: Why should we care if it cannot predict HIC?
A: Because it still orders work and flags the worst candidates, and
it costs nothing to run before synthesis. The test that matters is
on your past designs, not on Jain.

Q: Why no machine learning?
A: Because 137 labelled antibodies is too small to train on, and a
model trained on them would likely memorise them. Rule based scores
with shown weights are honest at this size.

Q: Why no humanness score?
A: A real one needs a germline comparison. A quick percent identity
would look precise and mean little, so I left it out.

Q: Why does cetuximab warn? It is an approved drug.
A: It is chimeric, part mouse, and it has 9 hot windows in our
count. A warn does not mean a drug fails. It means look at it before
you spend synthesis money. Eight of ten approved drugs pass, which
is the minimum this tool must do.

Q: Why is CDR-H3 missing in 15 Jain antibodies?
A: The YYC or WGQ signpost was not found in those sequences, often
because of numbering or a short sequence. We give a middle score and
flag it instead of guessing.

Q: What would you do with our data?
A: Run the ranker blind on 100 past designs with known lab outcomes,
then report where it was right and wrong, and which flag would have
saved a synthesis round. No model training on your data without your
say so.

Q: What is version 2?
A: ANARCI numbering for real CDR boundaries, structure based TAP
scores, and charge shown as a trade-off, not hidden in one number.
Only after the blind test on your data shows version 1 is worth
building on.

Q: How long did this take, and who wrote the code?
A: Three days, built by my agent Juno under my direction. I am
learning Python and git now, so I can explain every metric and every
file, but I did not hand type every line. Say that plainly if asked.
Do not claim you wrote code you cannot explain.

## What NOT to say

- Do not say it predicts binding, affinity, or clinical success.
- Do not say 1.37x without also saying the correlations are near zero.
- Do not say it is TAP. Say TAP style, sequence only.
- Do not invent a number you do not have. If you do not know, say
  "I do not know, I will check the code and come back."
- Do not offer to build a full AbInitio clone. That is their platform,
  years of work, and a wet lab. This tool is a filter, nothing more.
