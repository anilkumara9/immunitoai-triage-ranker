# Learn pack: Antibody Triage Ranker

Read this in order. Do not send anything to ImmunitoAI until you can say Part 2 and Part 4 out loud without looking.

## Part 1. The problem, in your own words

1. ImmunitoAI designs new antibodies from a target structure, with no animal source and no starting antibody.
2. For one target they design 1,000 to 10,000 candidates.
3. Making a few takes about a week. Making a large library takes 6 to 8 weeks.
4. So the hard part is not making more designs. It is choosing which ones to make first.
5. A design can bind and still fail as a drug, because it clumps, falls apart, or has weak chemical points.
6. This tool does not predict binding. It never claims to.
7. It ranks designs by how makeable they look, from sequence only.
8. It flags risks a scientist can read, with a reason for each flag.
9. It orders the reading list. It never drops a candidate on its own.
10. The test that matters is on their own past designs, not on public data.

## Part 2. The tool in 30 seconds

Say this: "Give it antibody sequences and it ranks them by developability, with a clear flag for each risk. It does not predict binding. The DeepSP axis is separate, HIC only, never hidden in a single score."

Run it from the repo root:

```
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_v2.csv
```

What goes in: a FASTA file of heavy and light chains. Headers end in `_H` for heavy and `_L` for light, for example `>trastuzumab_H` and `>trastuzumab_L`.

What comes out: a CSV, one row per antibody, sorted by Pareto front, then by total score inside a front. Each row has the axes, the flags, and one action: make first, review flags first, later, or deprioritise.

The other four commands:

```
python3 -m src.cli benchmark
python3 -m src.cli feedback past_designs.csv -o results/feedback.json --format json
python3 -m src.cli cards examples/therapeutics.fasta -o results/cards
python3 -m src.cli targets
```

## Part 3. Line by line walkthrough of the main flow

Say it in this order, in your own words.

Step 1. Read the FASTA file. The tool reads pairs of heavy and light chains by name. A bad sequence is skipped, listed in an errors file, and the rest are still ranked. A file over 50 MB is rejected.

Step 2. Cut each chain to the variable domain. The tool finds the end of framework 4, the WGQG motif for heavy and FGQG for light, and cuts there. This cut is exact on all 20 chains of the 10 KEGG examples, error 0 residues. Only the variable domain is scored, because the constant part is the same for every antibody and would hide the real differences.

Step 3. Find CDR-H3. CDR-H3 is the most variable loop of the heavy chain, and it does much of the binding work. The tool finds it between the conserved cysteine start motifs and the tryptophan end motifs. It is found in 137 of 137 Jain antibodies.

Step 4. Score each axis. There are eight axes, each reported separately. Lower is better on every axis in the sort. Here is each one in one plain sentence.

- Aggregation hot windows: counts short sticky patches in the variable region, which can make the antibody clump.
- Mean hydrophobicity: the average stickiness of the variable region, a rough solubility proxy.
- Liabilities total: counts weak chemical points, such as NG and DG motifs and every methionine, with their positions.
- AC-SINS charge risk: the absolute charge of the variable region, which goes with worse AC-SINS on Jain, so higher is worse for that test.
- HIC charge risk: the negative of the charge, because higher charge goes with lower HIC on Jain, so charge helps one test and hurts the other.
- CDR-H3 length risk: how far the CDR-H3 length sits from the Jain median of 12 residues, length only, not shape or chemistry.
- Humanness: how close each chain is to the nearest human germline V gene, out of 129 genes, as a percent.
- DeepSP SAP_pos_CDR: a learned surface score for the CDR regions, supplied in a file, HIC only, never part of the total score.

Step 5. Sort by Pareto front. A Pareto front is a trade off list. A candidate is on front 1 if no other candidate beats it on all three sort axes at once: aggregation windows, liabilities, and AC-SINS charge risk. Front 1 is not a winner list. It is the list of candidates where no one choice is clearly better than another on all three axes. Front 2 is the next set once front 1 is removed, and so on. The other axes are shown on every row and used for flags, but they are not part of the front sort, because using all seven axes puts 123 of 137 on front 1, which is no ranking at all.

Step 6. Add hard flags. A flag fires when a value sits outside the real clinical range from Jain 137, for example hot windows over 8, CDR-H3 length outside 8 to 18, or a methionine in CDR-H3. A flag changes the action to "review flags first". It never drops a candidate.

Step 7. Assign the action. Make first means front 1 with no hard flags. Review flags first means front 1 with a flag. Later means a later front. Deprioritise means a late front, and it is a reading order, not a verdict. On the 10 examples the result is 2 make first, 6 later, 2 deprioritise.

Step 8. Add DeepSP, only when a descriptor file is given. The command is:

```
python3 -m src.cli rank examples/therapeutics.fasta -o results/ranked_deepsp.csv --deepsp results/deepsp_therapeutics.csv
```

DeepSP is a published tool that predicts 30 surface descriptors from sequence. Only one ships here: SAP_pos_CDR, lower is better. The file carries the value for each antibody, measured earlier by the DeepSP step. The value appears as its own column, and over 34.42 it adds the flag "high DeepSP SAP_pos_CDR (HIC risk)". It is HIC only. It does not predict AC-SINS or binding. It never goes into the total score. Without the file the ranker works exactly as version 2 did and says the axis is absent. With the file, atezolizumab at SAP 38.1 moves from make first to review flags first, which is the axis doing its job.

Step 9. Write the output. The CSV is the main output. Add `--json` for the same rows as JSON. Add `--cards` to write one Markdown card per front 1 candidate. The card is one page per antibody, with all axes, flags, and reasons, so a scientist can read one candidate without opening a spreadsheet.

Step 10. Feedback, the command for their test. The command is:

```
python3 -m src.cli feedback past_designs.csv -o results/feedback.json --format json
```

Give it a CSV of past designs with heavy chain, light chain, and lab outcome, pass or fail. It reports, for every flag, how often flagged designs really failed, which is precision, and how many of the failures the flag caught, which is recall, plus the false negative rate. This is the honest part of the tool: it measures whether the flags were right, on their data, instead of asking them to trust the flags.

## Part 4. The numbers you must know by heart

Learn the number, what it means, and what it does NOT mean.

| Number | What it means | What it does NOT mean |
|---|---|---|
| v2 total score AUC 0.522 | The total score separates good from not good barely better than random. Random is 0.50. Good means HIC under 10 minutes and AC-SINS under 5 nm, 54 good out of 137 on Jain 137. | It does not mean the tool is useless. It means the total score is a weak sort, and the flags and the DeepSP axis are the useful parts. |
| DeepSP AUC 0.706 on Jain 137, 0.745 on Jain 2024 | SAP_pos_CDR separates good from not good on HIC, on both sets, better than the v2 total score on both sets. HIC correlation is 0.560 on Jain 137 and 0.649 on Jain 2024. Median good is 28.88 on Jain 137, not good is 34.42. | It does not mean DeepSP predicts good vs bad on its own. Good includes AC-SINS, and DeepSP has no AC-SINS signal, so the AUC is driven by the HIC half. It is a HIC risk axis only. |
| ESM-2 t6 AUC 0.629 on Jain 137, 0.361 on Jain 2024 | The protein language model score looked better than v2 on the first set, then failed on the held out set of 43 antibodies, worse than random there. Top 10 percent holds 0 good out of 4 on Jain 2024. | It does not mean ESM-2 is a bad model. It means this one score did not replicate, so it does not ship. The values are kept in the repo for reuse. |
| Pareto front 1 enrichment 0.78x | Front 1 holds 13 candidates, 4 good, which is 30.8 percent, less than the 39.4 percent good in the whole set. Enrichment under 1 means worse than random. | It does not mean Pareto sorting is broken as a method. It means it shows trade offs, it does not find winners on this data. |
| False negative rate 79.6 percent | 79.6 percent of the good antibodies sit in deprioritise. The deprioritised set holds 45.7 percent good, more than front 1 holds. On Jain 2024, front 1 holds 0 good out of 7. | It does not mean the tool should be thrown away. It means never use it to drop a candidate. Use it to order reading and to flag risks only. |

If you forget the detail, remember this one line: the total score is near random, the Pareto front is worse than random, and only DeepSP for HIC is real, on both sets.

## Part 5. Hard questions Aridni Shah or Trisha might ask

**Why not predict binding?**

Binding is the hardest part of the problem, and it is the part their platform already does. A sequence only score cannot tell you if an antibody binds a real target, and anyone who claims that from a small student project is guessing. This tool answers a different question, which designs look makeable, and it says so in every file, so the limit is stated before any result is shown.

**Why is your total score near random?**

Because the total score adds up rough proxies, and rough proxies do not predict lab assays. The benchmark says so plainly: AUC 0.522, per assay correlations near zero, none significant. The score was never fitted to the data, which is honest but also means it cannot learn what the data says. The useful parts are not the total score. They are the flags, which have measured precision and recall, and the DeepSP axis, which beats the total score on both sets for HIC.

**Why should we trust DeepSP?**

Because it passed the same test twice. On Jain 137 it gives HIC correlation 0.560 and oriented AUC 0.706. On Jain 2024, 43 antibodies with zero overlap, it gives HIC correlation 0.649 and oriented AUC 0.745. The other 29 DeepSP descriptors did not pass both sets, and the 3 descriptor combo adds nothing over SAP_pos_CDR alone on Jain 2024, so they do not ship. Trust is still limited: it is HIC only, with no AC-SINS signal, and the real test is whether it holds on their own past designs.

**What if your flags are wrong on our data?**

Then drop the tool, or drop the flag that was wrong. That is exactly what the feedback command is for. Give it 100 past designs with lab outcomes, blind, and it reports per flag precision and recall and the false negative rate. If flagged candidates do not contain more real failures than unflagged ones, the flags failed on their data, and the tool should not be used. No flag has been tested on their data yet, only on public clinical antibodies, so this question is still open.

**What do you want from us?**

One test, not a job and not money. Run the ranker blind on 100 of your past designs where you already know the lab result, good and bad, and tell me what it got wrong. The three questions to answer are: did flagged candidates contain more real failures, did any real winner sit in deprioritise and why, and which flag would have saved a synthesis round. If you can share the designs or let me run the ranker under your rules, I will report back what it got right and what it got wrong, in the same plain form as the brief.

## Part 6. Self quiz

Answer without looking. Check your answers at the end. Do not send anything until you get at least 8 of 10 right.

1. What problem does this tool solve, and what problem does it NOT solve?
2. What goes into the rank command, and what comes out?
3. What is a Pareto front, in one sentence?
4. What does the action "deprioritise" mean, and what does it NOT mean?
5. What is the v2 total score AUC, and what does 0.50 mean?
6. What is the DeepSP AUC on Jain 137 and on Jain 2024, and what is it HIC only for?
7. Why does ESM-2 t6 not ship?
8. What is the false negative rate, and what does it tell you about dropping candidates?
9. What does the feedback command need as input, and what does it report?
10. What is the one ask to Aridni Shah and Trisha Chatterjee?

### Answers

1. It ranks designs by how makeable they look, so the lab can choose which to make first. It does not predict binding.
2. A FASTA file of heavy and light chains goes in. A CSV comes out, one row per antibody, sorted by Pareto front, with axes, flags, and one action.
3. A candidate is on front 1 if no other candidate beats it on all three sort axes at once.
4. Deprioritise is a reading order, read it later. It does not mean the candidate is bad or should be dropped.
5. AUC 0.522. Random is 0.50, so the total score is barely better than random.
6. AUC 0.706 on Jain 137 and 0.745 on Jain 2024. It is HIC only, with no AC-SINS signal.
7. It gave AUC 0.629 on Jain 137 and 0.361 on Jain 2024, worse than random on the held out set, so it did not replicate.
8. 79.6 percent of good antibodies sit in deprioritise. It tells you never to drop a candidate on score alone.
9. It needs a CSV of past designs with heavy chain, light chain, and lab outcome, pass or fail. It reports per flag precision and recall, and the false negative rate.
10. Test it blind on 100 of their past designs with known lab outcomes, and report what it got wrong.
