# ImmunitoAI Antibody Triage Ranker: Research for v2

Date: 3 December 2026
Purpose: decide what v2 should use, what it should copy later, and what it should skip.
Scope: sequence-first triage, Python only, no GPU assumed, no paid APIs.
Reader: a BCA student building the ranker, and anyone checking its claims.

## How this file was made, and what was actually checked

This is web research plus one local check. It is not a benchmark run.

Sources were found with web search and page reads on 3 December 2026. Every major claim below has a source link, or it is marked unverified. Where two secondary sources disagreed, both numbers are shown and neither is treated as settled. Do not quote a secondary summary as if it were the paper.

Local check done on this VM on 3 December 2026:

- Python 3.12.3, pip 24.0.
- `torch` is not installed.
- `anarci` is not installed.
- `anarcii` is not installed.
- `hmmscan` was not found on PATH.
- v1 requirements are only `scipy>=1.11`.

No model in this file was installed or run on this VM for this research. So "CPU runnable" below means the source says it can run on CPU, or the method is plain Python arithmetic. It does not mean "tested here". The one exception is v1 itself, which is pure Python plus scipy and already runs here.

A short rule used throughout: open code is not the same as open weights, and free to read is not the same as free for commercial use. Check code licence, weights terms, and any dependency licence separately before shipping anything.

## v1 baseline, in plain words

v1 is in `src/ranker.py` and its benchmark is in `results/benchmark.md`. Read that file before changing weights.

- Input: heavy and light variable sequences only. No structure, no language model, no private data.
- Scores: aggregation hot windows, a solubility proxy, chemical liabilities, charge and pI, CDR-H3 length. One total score.
- Jain 137 result: top 10 percent holds 7 good out of 13, against 39.4 percent good overall. Enrichment 1.37x.
- Total score Spearman rho is near zero for every assay: HIC 0.010, AC-SINS 0.032, CSI-BLI 0.076, SAS -0.042, SGAC-SINS 0.066. None is significant.
- The useful diagnostic is a trade-off, not a single score. Fv net charge vs HIC rho -0.291 (higher charge, lower HIC, good). Fv net charge vs AC-SINS rho +0.325 (higher charge, higher AC-SINS, bad). pI shows the same pattern. CDR-H3 length vs HIC rho +0.243.
- CDR-H3 was missed in 15 of 137 in v1. That is a numbering and CDR definition problem first, not a scoring problem.
- Humanness was omitted in v1.

So v2 should not try to fix this by tuning one total score harder. It should keep separate scores, show trade-offs, fix CDR finding, add a humanness proxy, and add one or two features that have a real link to a named assay. That is the test for every tool below.

## 1. Developability predictors: TAP, CamSol, Aggrescan3D, Protein-Sol, DeepSP, ThermoMPNN

### 1.1 TAP, Therapeutic Antibody Profiler

What it does: TAP builds a homology model of the variable domain, then flags five things against the distribution seen in clinical-stage therapeutics: total CDR length, patches of surface hydrophobicity (PSH) in the CDR vicinity, patches of positive charge (PPC), patches of negative charge (PNC), and heavy/light surface charge asymmetry (SFvCSP). Amber means in the outer 5 percent. Red means outside the clinical-stage range.

Paper: Raybould et al., PNAS 2019. Source: https://www.pnas.org/doi/10.1073/pnas.1810576116

Thresholds as summarised in a secondary page (check against the paper before hard-coding them): total CDR length amber 54 to 60, red above 60; PSH amber 83.84 to 100.71 or 156.20 to 173.85, red below 83.84 or above 173.85; PPC amber 1.25 to 3.16, red above 3.16; PNC amber 1.84 to 3.50, red above 3.50; SFvCSP amber -20.40 to -6.30, red below -20.40. Source for those numbers: https://www.tamarind.bio/tools/tap

Input: variable domain sequence only. The tool builds the model itself.
Access: free web tool at the Oxford OPIG SAbPred site. The paper says TAP is freely available there.
Local install: no standalone TAP code or pip package was found in the searches for this file. Treat TAP as web-only unless a code link is found later. Unverified: whether the current SAbPred TAP page still runs, and whether it has an API or batch mode.
Licence: the PNAS paper is CC BY. That covers the paper, not a code licence. No TAP code licence was found. Unverified.
CPU: web use needs no local compute. A local reimplementation would need a structure model first, so TAP itself is not a CPU shortcut.
Verdict for v2: integrate later, as TAP-style flags, not as TAP itself. Copy the idea: five separate flags with clinical-stage cutoffs, no single score. Do not call the web tool inside the ranker for bulk scoring. Use it to spot-check top candidates by hand. The charge asymmetry idea (SFvCSP) is directly relevant to the v1 charge trade-off, because it separates heavy vs light charge instead of using total charge alone.

### 1.2 CamSol

What it does: predicts intrinsic solubility from sequence. It combines hydrophobicity, charge, and alpha-helix and beta-sheet propensity per residue, and gives a per-residue profile plus an overall score. It is good at ranking small changes, including single mutations, which helps antibody design.

Versions found: CamSol intrinsic (sequence), CamSol structurally corrected (needs a PDB), CamSol-pH / version 3.0 (adds pH, using Henderson-Hasselbalch charges, pH-dependent logD, and pKa values), and CamSol-PTM (non-natural amino acids, needs sequence plus SMILES for the modified residue).

Sources: https://academic.oup.com/bib/article/24/2/bbad004/7017367?searchresult=1 and https://portal.valencelabs.com/blogs/post/predicting-peptide-solubility-with-camsol-and-camsol-ptm-2-tXhLM1aCk1oww7h

Input: sequence for intrinsic mode; PDB for structurally corrected mode; pH for version 3.0.
Access: web server at the Cambridge Chemistry of Health site. Registration is free for academic users. The Valence summary says CamSol is free for academics and licensed for industry users. That is a secondary summary; read the server terms before any commercial use.
Local install: no public standalone CamSol code or pip package was found in the searches for this file. Treat it as web-only. Unverified: whether any code is shared on request.
CPU: web use needs no local compute. Local use is not available from the sources found, so CPU status for a local copy is not applicable.
Verdict for v2: use later, by hand, for top candidates. Do not depend on it in code. For v2 code, keep a simple local solubility proxy and label it as a proxy, not as CamSol. If v2 later adds pH, copy the CamSol-pH idea (charge changes with pH) rather than copying its exact tables, which were not verified here.

### 1.3 Aggrescan3D, A3D 2.0

What it does: predicts aggregation from 3D structure. It projects an experimental aggregation propensity scale onto the structure, keeps solvent-exposed patches, and drops buried hydrophobic residues that do not matter in the folded state. It gives per-residue scores, finds exposed aggregation-prone patches, and can suggest mutations. Version 2.0 adds dynamic mode for larger and multimeric proteins, mutation effect on solubility and stability, rapid screening, and a REST service.

Sources: https://academic.oup.com/nar/article/43/W1/W306/2467885?login=false and https://pubmed.ncbi.nlm.nih.gov/30825368/

Input: PDB file. Sequence alone is not enough. That is the key limit for v1.
Access: free web server at A3D 2.0. The paper says A3D 2.0 is freely available there.
Local install: a standalone package exists, distributed under MIT licence, described as free for academic and non-profit users. Source code is at the Bitbucket repo named in the paper. But the standalone package is described as a Python 2.7 package. That is old. On this VM, Python is 3.12.3. Do not assume the Python 2.7 package installs cleanly on Python 3.12. Optional parts need FoldX for stability and mutation work (FoldX is free for academic use, licence from its own site) and CABS-flex for dynamic mode. Unverified here: whether the Bitbucket repo still works, whether a Python 3 fork exists, and the exact commercial terms (the paper wording says MIT but also says free for academic and non-profit users, so read the licence file before commercial use).
CPU: static mode is ordinary structure arithmetic and should run on CPU once a PDB exists. Dynamic mode is heavier. No CPU time was verified here.
Verdict for v2: integrate later, only after v2 has a structure step. For now, use the web server by hand on a small shortlist, after IgFold or ABodyBuilder2 gives a PDB. Do not put A3D 2.0 in the main v2 path. A sequence-only aggregation scale (the older Aggrescan idea) is a possible local proxy, but it is not A3D, so label it honestly if used.

### 1.4 Protein-Sol

What it does: predicts protein solubility from sequence, as a score from 0 to 1. It was trained on E. coli protein solubility in a cell-free expression system. It uses 35 sequence properties, then a final model with 10 features. The reported correlation between calculated and experimental values is 0.621. A predicted solubility of 58 percent gave the best separation of the lowest and highest 5 percent subsets in ROC analysis.

Source: https://academic.oup.com/bioinformatics/article/33/19/3098/3857748 and https://pubmed.ncbi.nlm.nih.gov/28575391/

Input: amino acid sequence.
Access: web server, no account registration or licence, per the paper. The server is at the University of Manchester.
Local install: no downloadable code was found in the searches for this file. Treat it as web-only. Unverified: whether the code is shared on request.
CPU: web use needs no local compute.
Verdict for v2: skip as a dependency, use as a cross-check. Two reasons. First, it was trained on E. coli cell-free expression, not on antibody formulation solubility, so a good Protein-Sol score is not proof an antibody will stay soluble at high concentration. Second, there is no local code to run. For v2, keep the local solubility proxy, and optionally compare a few candidates against Protein-Sol by hand. Do not present a Protein-Sol score as an antibody solubility prediction without that caveat.

### 1.5 DeepSP

What it does: a convolutional neural network that predicts spatial properties directly from sequence, with no molecular dynamics run and no structure. It predicts SAP (spatial aggregation propensity) and SCM (spatial charge map) scores across antibody variable regions, plus about 30 spatial descriptors in total. Those descriptors can then be used as features to predict aggregation rate, viscosity, and related stability properties.

Source: https://spj.science.org/doi/10.1016/j.csbj.2024.05.029

Training: 20,530 antibody sequences. Linear correlation between DeepSP scores and MD-derived scores for 30 properties was 0.76 to 0.96, average 0.87. DeepSP descriptors were used to predict aggregation rate for 21 antibodies, with performance similar to the earlier MD-based study. The paper also reports a strong correlation of 0.97 for aggregation rate prediction, with leave-one-out cross-validation correlation 0.75. Those two numbers describe different evaluations; do not quote 0.97 as the general result.

Input: antibody variable region sequence.
Access: code and parameters are freely available at the GitHub repo named in the paper, and a web app is hosted on Render. The repo path given in the paper is the Lailabcode DeepSP repo.
Licence: a secondary licence review dated 30 September 2026 lists Lailabcode/DeepSP as MIT, based on the GitHub licence API. Source: https://www.ranomics.com/downloads/developability-guide.pdf That is secondary. Verify the LICENCE file in the repo itself before reuse or redistribution.
CPU: DeepSP is a CNN and needs PyTorch. It is small compared with a language model, so CPU inference is plausible for a few hundred sequences, but no CPU time was verified here, and torch is not installed on this VM. The related AbDev layer from the same group predicts 12 biophysical properties from DeepSP features; its code is also listed as freely available. That is a later step, not a v2 day-one step.
Verdict for v2: integrate later, as the first learned feature after ANARCI. It is the best fit in this section for v2 because it is sequence-only, antibody-specific, and gives SAP and SCM, which map directly onto the v1 gaps (aggregation patches and charge patches). But do not add it until torch is installed in a separate environment and a small test passes on Jain 137 without fitting to Jain. If DeepSP install fails, the fallback is a plain sequence SAP proxy: average hydrophobicity over a sliding window, reported separately, not called SAP.

### 1.6 ThermoMPNN

What it does: predicts change in folding stability (ddG, in kcal/mol) for a point mutant, given a starting structure. It is a graph neural network, transfer-learned on frozen ProteinMPNN features. It reads backbone geometry. It does not predict whole-antibody developability, viscosity, or aggregation. It answers one narrow question: does this single mutation make this fold more or less stable.

Sources: https://www.pnas.org/doi/abs/10.1073/pnas.2314853121?cookieSet=1 and https://github.com/kuhlman-lab/thermompnn/blob/HEAD/README.md

Input: PDB plus chain plus position plus mutant amino acid. A site-saturation scan script is provided.
Access: code on GitHub, Kuhlman-Lab ThermoMPNN. Weights ship in the repo. A Colab notebook is linked from the README for no-install use.
Licence: a secondary page says ThermoMPNN is MIT licensed, the licence covers the checkpoints in the repo, and there is no account, API key, or GPU in the workflow. Source: https://heurekaskills.com/thermompnn/ That is secondary. Verify the repo LICENCE before reuse.
CPU: the same secondary page says the checkpoint is 39 MB, inference is CPU-only, and a full site-saturation scan of a 200-residue chain finishes in well under a minute on a laptop. That CPU claim was not verified here. The paper itself reports GPU times: site-saturation in 2 seconds for a 105-residue protein and 8 seconds for a 693-residue protein on a single GPU. Do not quote the laptop claim as verified.
Install catch: the secondary page says the project needs Python 3.10, with requires-python at least 3.10 and below 3.11, and it was verified on 3.10.20. This VM has Python 3.12.3. So ThermoMPNN needs a separate Python 3.10 environment, not the main v2 environment. Also watch the sign convention: the secondary page warns the output sign is opposite to the experimental data files shipped in the same repo, and the position column is not a residue number. That warning was not verified here, but it is a reason to test with a known mutant before trusting any output.
Verdict for v2: skip for triage, use later for mutation ranking only. ThermoMPNN cannot rank unmutated candidates, because it needs a mutant and a structure. It becomes useful only after v2 picks a lead and asks "which single change might stabilise it". Even then, run it in a separate Python 3.10 env, on a PDB from IgFold or ABodyBuilder2, and check the sign on a control first.

### Table for section 1

| Tool | What it does | Open or commercial | CPU runnable | Verdict for v2 |
|---|---|---|---|---|
| TAP | Five clinical-stage flags from a homology model: CDR length, PSH, PPC, PNC, SFvCSP | Free web tool; paper CC BY; no code licence found | Web only; local copy would need structure | Integrate later as TAP-style flags; spot-check by hand now |
| CamSol | Sequence solubility profile and score; pH and PTM versions exist | Free for academics, licensed for industry; web server with free registration; no standalone code found | Web only from sources found | Use later by hand for top candidates; keep local proxy in code |
| Aggrescan3D 2.0 | Structure-based exposed aggregation patches, per-residue scores, mutation suggestions | Free web server; standalone MIT but described as free for academic and non-profit users; Python 2.7 package | Static mode is CPU-plausible once a PDB exists; not verified here | Integrate later, after a structure step; do not put in main v2 path |
| Protein-Sol | Sequence solubility 0 to 1, trained on E. coli cell-free expression | Web server, no registration or licence per paper | Web only from sources found | Skip as a dependency; hand cross-check only, with the E. coli caveat |
| DeepSP | Sequence-only CNN predicting 30 SAP and SCM spatial descriptors, no MD | Code and params freely available on GitHub; MIT per secondary licence review, verify in repo | Needs PyTorch; CPU plausible for small sets, not verified here | Integrate later, first learned feature after ANARCI; test on Jain without fitting |
| ThermoMPNN | ddG for a point mutant from a PDB, in kcal/mol | Code on GitHub; MIT per secondary page, verify in repo; weights in repo | CPU-only per secondary page; paper reports GPU times only | Skip for triage; use later for mutation ranking in a separate Python 3.10 env |

## 2. Protein language models: ESM-2, AntiBERTy, AntiBERTa, SaProt

A language model does not predict developability by itself. It gives embeddings: numbers that summarise what a sequence looks like compared with sequences it was trained on. Those embeddings can be features for a small model, or they can be used for a simple score such as masked-token likelihood (how surprising each residue is). Any claim that "ESM predicts solubility" without a trained head on top is wrong. The head and its training data are the predictor.

### 2.1 ESM-2

What it is: a general protein language model family from Meta, trained by masked language modelling on UniRef50. Sizes published in the original repo, with embedding dimensions:

| ESM-2 size | Embedding dimension |
|---|---|
| 8M | 320 |
| 35M | 480 |
| 150M | 640 |
| 650M | 1280 |
| 3B | 2560 |
| 15B | 5120 |

Source: https://www.bobobk.com/en/esm-model-family-comparison.html and https://raw.githubusercontent.com/facebookresearch/esm/main/esm/pretrained.py

Checkpoints on Hugging Face are named like `facebook/esm2_t6_8M_UR50D`, `facebook/esm2_t12_35M_UR50D`, `facebook/esm2_t30_150M_UR50D`, `facebook/esm2_t33_650M_UR50D`, and so on. Load with `transformers` (`AutoTokenizer`, `EsmModel`) or with the `fair-esm` package.

CPU: 8M and 35M are small and run on CPU in reasonable time for hundreds of short antibody variable domains. 150M also runs on CPU, slower, and is the largest size to try without a GPU. 650M on CPU is slow and memory-heavy for batch work; 3B and 15B are not CPU triage tools. No CPU seconds were measured here, because torch is not installed. Treat "reasonable" as: 8M for a smoke test, 35M for routine v2 features, 150M only if 35M is too weak on a held-out test and the run time is still acceptable. Do not start with 650M.

What it can and cannot do for antibodies: it can give a general protein embedding and a likelihood score. It was not trained only on antibodies, so it does not know antibody-specific patterns as well as AntiBERTy does. It cannot predict HIC, AC-SINS, viscosity, or Tm on its own. It can be a feature for a small ridge or logistic model trained on a labelled set, but Jain 137 is too small to train a 640-dimension model without overfitting. That is a hard limit. Use mean-pooled embeddings with strong regularisation, or use a single scalar such as mean masked log-likelihood, and validate with a similarity split, not a random split.

Licence: ESM-2 code and weights are generally described as open, but no licence file was read for this file. Unverified. Check the Hugging Face repo licence before shipping embeddings as part of a product.

Verdict for v2: use now, but small and honest. Add ESM-2 8M first as a smoke test, then 35M if the install works. Use mean-pooled embeddings only as an optional feature, and report a likelihood score separately. Do not let ESM dominate the ranker. If torch install fails, skip ESM in v2 and keep the pure Python ranker.

### 2.2 AntiBERTy

What it is: an antibody-specific transformer, 8 layers, 512 hidden units, 8 heads, 26M parameters. Pre-trained on 558M natural antibody sequences from the Observed Antibody Space (OAS). Trained with masked language modelling plus classification heads for species, chain type, and CDR grafting. It is the language model inside IgFold.

Sources: https://pypi.org/project/antiberty/ and https://huggingface.co/jeffruffolo/AntiBERTy

Install: `pip install antiberty`. Needs Python 3.10 or higher, PyTorch 2.0 or higher, transformers 4.36 or higher. Weights are about 100 MB (104 MB safetensors on Hugging Face) and download from Hugging Face on first use, then cache. A local copy can be used by pointing at a directory with `config.json`, `model.safetensors`, and `vocab.txt`.

Limits: expects antibody variable domains of roughly 100 to 130 residues per chain, maximum 510 residues. Trained on heavy and light chains from human, mouse, rat, rabbit, rhesus, and camelid repertoires. Outputs for other proteins or full-length antibody chains are not meaningful, per the Hugging Face page. It is trained on single chains separately and cannot understand paired heavy plus light sequences as a pair, per a secondary model table. Source for the paired limit: https://amulety.readthedocs.io/en/stable/included_models.html

CPU: 26M parameters is small. CPU inference is plausible for hundreds of sequences. No CPU time was verified here, and torch is not installed on this VM. The 100 MB weight download needs internet on first use.

What it can do: antibody-aware embeddings, a likelihood score that is more antibody-relevant than ESM-2, and features for IgFold. What it cannot do: predict developability on its own, predict binding, or replace a labelled assay model.

Licence: no licence was stated on the PyPI or Hugging Face pages read for this file. Unverified. Check the repo licence before reuse in a commercial product.

Verdict for v2: use now, alongside ESM-2 35M, as the antibody-specific embedding. It is the best size-to-value trade in this section: 26M, antibody-trained, pip-installable. Test both AntiBERTy and ESM-2 35M as features, keep whichever helps on a held-out split, and do not keep both if they add nothing.

### 2.3 AntiBERTa and AntiBERTa2

What they are: AntiBERTa is a 12-layer antibody transformer, pre-trained on OAS. Source: https://www.cell.com/patterns/fulltext/S2666-3899(22)00132-5 and https://pmc.ncbi.nlm.nih.gov/articles/PMC9278504/

AntiBERTa2 is a RoFormer model, pre-trained on 1.54 billion unpaired and 2.9 million paired human antibody sequences, per a secondary model table. Source: https://amulety.readthedocs.io/en/stable/included_models.html

What they were used for: AntiBERTa was fine-tuned to predict the paratope (binding site) from sequence. AntiBERTa2 adds paired heavy and light data and a structure contrastive step, per a secondary summary.

Install and licence: no pip install command or licence was verified for AntiBERTa or AntiBERTa2 in the searches for this file. Unverified. Do not assume they are pip-installable like AntiBERTy.

CPU: size was not verified here. Do not quote a parameter count for AntiBERTa or AntiBERTa2 from memory. Unverified.

Verdict for v2: skip. AntiBERTy already covers the antibody embedding need at 26M. AntiBERTa adds paratope prediction, which v2 triage does not need, and its install path was not verified. Revisit only if v2 later adds a binding-site feature.

### 2.4 SaProt

What it is: a structure-aware protein language model. It pairs each amino acid with a Foldseek 3Di structural state, so each token is a residue plus a local structure letter. Trained on about 40 million protein sequences and structures. It can be used for representation extraction, zero-shot mutation effect prediction, inverse folding, and fine-tuning.

Source: https://www.biorxiv.org/content/biorxiv/early/2024/03/21/2023.10.01.560349.full.pdf and https://huggingface.co/OneScience-Group/SaProt

Sizes: 35M, 650M, and 1.3B checkpoints are listed. The 35M model was trained on 40M AF2 structures; the 650M and 1.3B models add PDB and other data. The 1.3B checkpoint weights are 5.21 GB, per a secondary container page. That size alone rules it out for CPU triage.

Input catch: SaProt needs a structure to make the 3Di tokens. It can run sequence-only by masking the structural half, but the official recommendation is to use SA-token inputs with structural information for the best results for the 35M and 650M models. So the full value needs a PDB first, plus Foldseek. Foldseek itself is GPL-3.0, per a secondary container page. That licence matters if SaProt output is shipped in a product.

CPU: the Hugging Face mirror page says SaProt supports inference on CPUs and GPUs. That is a general statement, not a timing claim for antibody batches. No CPU time was verified here. The 35M checkpoint is the only size worth trying on CPU, and even then only after a structure step exists.

What it can and cannot do for antibodies: it can give structure-aware embeddings and mutation effect scores for general proteins. It was not built as an antibody developability predictor. It cannot predict HIC, AC-SINS, or viscosity on its own. It is the wrong first model for v2 triage, because v2 has no structure yet and no labelled head.

Licence: code is MIT, per a secondary container page. Weights are listed as MIT and ungated on Hugging Face in the same secondary page. Verify both in the official repo before reuse. Foldseek is GPL-3.0, which is a separate licence to check.

Verdict for v2: skip. Revisit only after v2 has reliable PDBs and a clear mutation-effect question. For triage, AntiBERTy plus ESM-2 35M is cheaper and more direct.

### 2.5 AbLang and AbLang2, noted briefly

AbLang is another antibody language model with separate heavy and light models. It appears in model tables alongside AntiBERTy and AntiBERTa. No install, size, or licence was verified for this file. Unverified. It is not needed for v2, because AntiBERTy already fills that slot. Do not add a third antibody language model without a head-to-head test on the same held-out split.

### Table for section 2

| Tool | What it does | Open or commercial | CPU runnable | Verdict for v2 |
|---|---|---|---|---|
| ESM-2 8M | General protein embeddings, 320-dim, masked LM likelihood | Open weights on Hugging Face; licence not read here, verify | Yes, small, plausible for hundreds of seqs, not timed here | Use now as smoke test |
| ESM-2 35M | General protein embeddings, 480-dim | Same as above | Yes, plausible for routine v2, not timed here | Use now as main general embedding |
| ESM-2 150M | General protein embeddings, 640-dim | Same as above | Yes but slower; largest to try without GPU | Integrate later only if 35M is too weak on held-out data |
| ESM-2 650M / 3B / 15B | Larger general embeddings | Same as above | No for triage on CPU; 650M slow, 3B and 15B not CPU tools | Skip |
| AntiBERTy | Antibody embeddings, 26M, 512-dim, trained on 558M OAS seqs | pip install antiberty; weights 104 MB from Hugging Face; licence not stated in pages read | Yes, plausible, 26M is small, not timed here | Use now, alongside ESM-2 35M |
| AntiBERTa | Antibody transformer, 12 layers, paratope prediction after fine-tuning | Install and licence not verified here | Not verified | Skip |
| AntiBERTa2 | RoFormer antibody model, unpaired plus paired human data | Install and licence not verified here | Not verified | Skip |
| SaProt 35M | Structure-aware embeddings, amino acid plus Foldseek 3Di token | Code MIT per secondary page; Foldseek GPL-3.0; weights MIT and ungated per secondary page, verify | CPU supported per HF mirror page, but needs structure for full value; not timed here | Skip for v2 triage; revisit after a structure step |
| SaProt 650M / 1.3B | Larger structure-aware embeddings | Same as above | No for CPU triage; 1.3B weights 5.21 GB per secondary page | Skip |

## 3. Structure: IgFold, ABodyBuilder2, ESMFold, AlphaFold limits for antibodies

The hard truth for structure in v2: every structure method is weakest exactly where antibodies matter most, CDR-H3. CDR-H3 has no canonical cluster, varies in length and sequence, and has weak co-evolutionary signal because it is made by V(D)J recombination, not inherited. So a structure score that treats CDR-H3 as certain is wrong. Use the predicted error as a feature, not just the coordinates.

### 3.1 IgFold

What it does: predicts antibody variable domain structure end to end from sequence. It uses AntiBERTy embeddings and attention as a stand-in for evolutionary information, then a graph network predicts backbone coordinates directly. It gives a per-residue accuracy estimate. It supports template structures and nanobodies. It predicts variable domains only, not antibody-antigen complexes and not the constant Fc region.

Source: https://www.nature.com/articles/s41467-023-38063-x?error=cookies_not_supported&code=325e1262-9282-4c3f-842d-5eb12ef7095d

Accuracy: on a benchmark of 197 paired antibodies and 71 nanobodies deposited after July 2021, IgFold reached mean CDR-H3 backbone RMSD 3.27 Angstrom, compared with 3.56 for AlphaFold-Multimer, 3.54 for ABlooper, and 3.57 for DeepAb, with framework RMSD under 0.5 Angstrom. For nanobody CDR3 it scored 4.25 Angstrom against 4.00 for AlphaFold2. Those numbers are from a secondary summary of the paper; check the paper table before quoting them in a report. The paper itself says deep learning methods converge on CDR-H3 accuracy, IgFold performed best on average, and about 20 percent of CDR-H3 loops predicted by IgFold and AlphaFold-Multimer were more than 4 Angstrom apart, meaning the methods often predict distinct conformations. The per-residue error estimate correlates with actual CDR-H3 error (Spearman rho 0.76 on paired antibodies, per a secondary summary).

Speed: predictions match AlphaFold accuracy while being much faster, under 25 seconds, per the paper abstract. A secondary summary says full-atom prediction averaged 23 seconds per paired antibody, against about 7 minutes for ColabFold AlphaFold-Multimer. That 23-second number is secondary; the paper's "under 25 s" is the safer quote.

Install: `pip install igfold`, or clone Graylab/IgFold. Source: https://pypi.org/project/igfold/0.4.0/ First use downloads pre-trained weights and needs network. Refinement needs PyRosetta for the manuscript method, or OpenMM if PyRosetta is not installed. OpenMM install is via conda. AbNumber is installed via conda from bioconda.

Licence: the PyPI page says code, data, and weights are made available for non-commercial use (including at commercial entities) under the JHU Academic Software License Agreement. Read that agreement before any commercial use. It is not MIT or Apache.

CPU: a Hugging Face mirror page says the model can run on CPU or accelerator devices supported by PyTorch, GPU is recommended, and PyRosetta refinement mainly uses CPU. Source: https://huggingface.co/OneScience-Group/IgFold That is a general statement. No CPU seconds were verified here. Expect CPU to be slower than the under-25-seconds GPU figure. For v2, run IgFold only on a shortlist (for example top 20 to 50), not on thousands of candidates, and skip PyRosetta refinement at first.

Verdict for v2: integrate later, as the structure step for a shortlist. It is the fastest antibody-specific structure tool that is pip-installable. Use its per-residue error as a flag: high predicted CDR-H3 error means "do not trust surface patch scores for this candidate". Do not use IgFold coordinates as if they were a crystal structure.

### 3.2 ABodyBuilder2, part of ImmuneBuilder

What it does: predicts antibody structure with a deep learning model trained only on antibody structures from SAbDab. It is part of ImmuneBuilder, with NanoBodyBuilder2 for nanobodies and TCRBuilder2 for T-cell receptors. It predicts an ensemble of four structures per antibody, and the spread gives an error estimate per residue.

Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC10227038/

Accuracy: on a benchmark of 34 recently solved antibodies, ABodyBuilder2 predicts CDR-H3 loops with RMSD 2.81 Angstrom, a 0.09 Angstrom improvement over AlphaFold-Multimer (2.90 Angstrom), while being over 100 times faster. IgFold and ABlooper were about 10 percent less accurate on CDR-H3 in that benchmark. ABodyBuilder2 was the most accurate antibody-specific tool in that test and the only one to consistently predict structures with correct stereochemistry, per the paper. Note the benchmark is only 34 antibodies. Do not treat 2.81 as a general CDR-H3 accuracy for all antibodies.

Speed: over 100 times faster than AlphaFold-Multimer, per the paper. No absolute seconds were given in the abstract text read here. Unverified: exact seconds per antibody on CPU or GPU.

Install: ImmuneBuilder is made freely available to download from GitHub (oxpig/ImmuneBuilder) and to use via the OPIG SAbPred webserver. A secondary build plan says `pip install ImmuneBuilder` is confirmed pip-installable. That install claim was not verified here by running pip. Treat it as secondary. Check the repo README before adding it to requirements.

CPU: no CPU or GPU time was verified here. The "100 times faster" claim is relative to AlphaFold-Multimer, not proof it runs fast on a laptop CPU. Unverified.

Verdict for v2: integrate later, as an alternative to IgFold for the shortlist. Pick one structure tool for v2, not both. ABodyBuilder2 has the better CDR-H3 number on a small benchmark and an ensemble error estimate. IgFold has a simpler pip install and a clearer CPU note. Test both on the same 10 to 20 Jain antibodies with known structures, if structures exist, and keep the one that installs cleanly. If neither installs cleanly, skip structure in v2 and keep v2 sequence-only.

### 3.3 ESMFold

What it does: predicts all-atom protein structure from a single sequence, with no multiple sequence alignment and no template search. It uses a frozen 3B-parameter ESM-2 encoder plus a folding trunk. It is a general protein folder, not antibody-specific.

Source: https://bio.rodeo/models/esmfold

Speed and size: on a single NVIDIA V100 GPU, ESMFold predicts a 384-residue protein in 14.2 seconds, about 6 times faster than a single AlphaFold2 model, and up to about 60 times faster on shorter sequences, before the alignment search is counted. That is a GPU number. The model is 3B ESM-2 plus a folding head of roughly 690M parameters, per a secondary model page.

CPU: CPU execution is technically supported by setting device to CPU, but is significantly slower and not recommended for production use, per a secondary implementation page. Source: https://deepwiki.com/aqlaboratory/insilico_design_pipeline/6.2.1-esmfold-implementation That page also says ESMFold requires GPU acceleration for practical use, with about 2 to 3 GB VRAM per sequence. Treat ESMFold as GPU-only for v2 purposes.

Antibody limit: ESMFold has no antibody-specific training and no CDR-H3 special handling. It will fold the framework well and be uncertain on CDR-H3, like other general folders. It also needs a single chain at a time; paired heavy plus light handling is not its design.

Access: the original `esm` package, Hugging Face Transformers, and a public ESM Atlas endpoint for sequences up to 400 residues. The public endpoint is a third-party server; do not send private sequences there without checking terms.

Verdict for v2: skip. It is too large for CPU triage, not antibody-specific, and IgFold or ABodyBuilder2 are better for the same job. Use ESMFold only if a general protein (not an antibody) needs folding later.

### 3.4 AlphaFold, AlphaFold-Multimer, AlphaFold 3: limits for antibodies

What AlphaFold does well: general protein folding from sequence plus a multiple sequence alignment (MSA). What it does poorly for antibodies: CDR-H3, and antibody-antigen docking.

Why CDR-H3 is hard: CDR-H3 has the largest sequence and structural diversity, often contributes most contacts with the target, and lacks evolutionary signal for the loop. A recent review states that accurately predicting structures of antibodies and their complexes remains difficult, and that AlphaFold3 has improved complex prediction but still needs extensive sampling and accurate scoring. Source: https://academic.oup.com/bib/article/27/4/bbag374/8732927

Numbers: a 2025 study of AlphaFold3 found, with one seed, 11.0 percent high-accuracy docking success for antibodies and 11.4 percent for nanobodies, median unbound CDR-H3 RMSD 2.73 Angstrom for antibodies and 2.30 for nanobodies. It also reports a 60 percent failure rate for antibody and nanobody docking with single-seed sampling. Source for those numbers: http://pubmed.ncbi.nlm.nih.gov/39975279/?fc=None&ff=20250225131749&v=2.18.0.post9+e462414 That is a PubMed record; check the full paper before quoting the docking numbers in a report. The same study notes antigen context improves CDR-H3 accuracy, especially for loops longer than 15 residues.

MSA limit: AlphaFold accuracy drops when the effective number of non-redundant sequences in the MSA (Neff) falls below about 30. CDR-H3 has weak co-evolutionary signal, so it is in that low-signal regime. Source for the Neff point: https://crvscience.com/wiki/alphafold That is a secondary wiki; treat the Neff threshold as a guide, not a paper quote.

Licence, important: AlphaFold 3 code is Apache 2.0, but the weights are under separate AlphaFold 3 Model Parameters Terms of Use. Those terms limit weights and output to non-commercial use by non-commercial organisations, forbid commercial use including research on behalf of a company, and forbid using output to train a similar structure prediction model. Source: https://raw.githubusercontent.com/TACC/alphafold3/main/WEIGHTS_TERMS_OF_USE.md and https://proteiniq.io/guides/alphafold-license-commercial-use Commercial use of AlphaFold 3 itself goes through a paid Google Cloud subscription with allowlist approval, per the same secondary licence guide. That commercial route was not verified here from Google's own page. Unverified.

AlphaFold 2 and the AlphaFold Database allow commercial use with attribution, per the same secondary licence guide. That is secondary; check the AlphaFold 2 licence before commercial use.

Verdict for v2: skip AlphaFold 3. Do not use AlphaFold Server for bulk triage, and do not use AlphaFold 3 weights in a product. AlphaFold 2 via ColabFold is a possible hand check for a single candidate, but it is slow (MSA search can take over 10 minutes per sequence, per the ESMFold literature) and not a triage tool. For v2, antibody-specific IgFold or ABodyBuilder2 is the right structure step, not AlphaFold.

### Table for section 3

| Tool | What it does | Open or commercial | CPU runnable | Verdict for v2 |
|---|---|---|---|---|
| IgFold | Antibody Fv structure from sequence, AntiBERTy embeddings, per-residue error | Code, data, weights for non-commercial use under JHU Academic Software Licence; pip install igfold | Can run on CPU per HF mirror page, GPU recommended; under 25 s is a GPU figure, CPU not timed here | Integrate later for shortlist only; use predicted error as a flag |
| ABodyBuilder2 | Antibody Fv structure, ensemble of 4, per-residue error, trained on SAbDab | Free download from GitHub and webserver; pip install per secondary page, not verified here | Not verified here; 100x faster than AlphaFold-Multimer is relative, not a CPU time | Integrate later as alternative to IgFold; test both, keep one |
| ESMFold | General protein structure from single sequence, no MSA, 3B ESM-2 plus folding trunk | Open code; check weights licence before use | No for CPU triage; CPU technically supported but extremely slow per secondary page | Skip |
| AlphaFold 2 / Multimer | General protein and complex structure from sequence plus MSA | Commercial use with attribution per secondary guide; verify licence | No for CPU triage; MSA search slow, GPU needed | Skip for triage; hand check only if needed |
| AlphaFold 3 | Biomolecular complex structure, diffusion model | Code Apache 2.0; weights non-commercial only, commercial via paid Google Cloud allowlist per secondary guide | No for CPU triage; heavy GPU | Skip; do not use weights or output in a product |

## 4. Data: SAbDab2, FLAb and FLAb2, Jain 137, Thera-SAbDab, OAS, PROPHET-Ab, DOTAD

The data problem in antibody developability is not "no data". It is "the wrong data for the question". Repertoire sequences are plentiful. Labelled developability measurements are scarce, small, and biased toward antibodies that already survived.

Rules for v2, from the sources below:

- Split by similarity and by time, not at random. Random splits leak near-duplicates and overstate performance.
- Do not train a large model on Jain 137. It is a benchmark, not a training set.
- Keep experimental labels and predicted labels separate. DOTAD mixes them; do not treat them as equal.
- Record the exact version and download date for every dataset. SAbDab2 and Thera-SAbDab update weekly.

### 4.1 SAbDab2, Structural Antibody Database

What it is: every antibody, nanobody, and antibody-antigen structure in the PDB, curated weekly by OPIG, with heavy/light pairing, antigen pairing, IMGT numbering, and V and J gene calls. Rebuilt as SAbDab2 in 2026, with a new site, identifier scheme, and JSON API.

Size: an API summary cited in a secondary page on 15 October 2026 gave 22,671 antibody instances, 11,724 PDB entries, and 6,953 SAbDab2 entries. A Zenodo ML release lists 16,415 structures from 8,992 PDB IDs, corresponding to 5,556 unique antibodies. Those two counts describe different cuts (live API vs a frozen ML release), so do not quote one as "the size of SAbDab2" without saying which cut. Sources: https://heurekaskills.com/sabdab/ and https://zenodo.org/communities/opig

Access: public API, no key, no account, per the secondary page. Bulk downloads from the SAbDab2 site and from Zenodo. Source: https://sabdab.opig.stats.ox.ac.uk/downloads

Licence: CC-BY 4.0 for SAbDab2 data, per the site. PDB coordinates inside are CC0, per the secondary page. Credit SAbDab2 when publishing.

Leakage-free splits: the Zenodo ML release ships standardised train and test splits, and says splits are backward-compatible, so models trained on earlier versions can be benchmarked on the most recent test split. It advises against splitting by date yourself. That is the closest thing to a leakage-free split in this section. For v2, use the shipped splits if structure data is used, and do not make a random split from the same PDB entries.

Good for: structure training and testing, CDR loop benchmarks, template lookup, checking whether a candidate is near a known structure.
Hard to obtain: nothing hard about access, but the data is structures, not developability labels. It does not tell you HIC or viscosity.

Verdict for v2: use now as a reference, not as a training set. Use it to check structure coverage for Jain antibodies, and to get the shipped ML splits if a structure model is tested later.

### 4.2 FLAb and FLAb2, Fitness Landscape for Antibodies

What it is: a public benchmark of antibody developability, built by curating experimental fitness data from published studies. Properties: thermostability, expression, aggregation, binding affinity, pharmacokinetics, polyreactivity, and immunogenicity.

FLAb (first version): 13,384 measurements from 17 mutational scans, six properties, per a 2026 review. Source: https://academic.oup.com/abt/article/9/4/508/8748294?login=false

FLAb2: more than 4 million antibodies from 32 studies, seven properties. It benchmarks 30 models. The headline result is sobering: most models (80 percent) fail to produce statistically significant correlations. That is the most important number in this section for v2. It means most protein AI models cannot yet consistently predict developability properties, even on a large benchmark. Source: https://www.cell.com/patterns/fulltext/S2666-3899(26)00222-9

Access: GitHub Graylab/FLAb. The README lists 241 datasets in seven property folders, each CSV with heavy (and optionally light) sequence columns and a fitness column. A web interface is listed. Source: https://raw.githubusercontent.com/Graylab/FLAb/main/README.md

Licence: dataset licences are listed per dataset in the repo data README, per the repo README. That means there is no single FLAb licence. Check the licence for each dataset used. Unverified here for any single dataset.

Leakage: most FLAb datasets are mutational scans around one parent antibody. A random split inside one scan leaks the parent and overstates performance. A split by parent antibody, or by study, is the honest test. The FLAb2 paper and review do not give a single "use this split" rule in the text read here. For v2, the safe rule is: test on a different parent and a different study from any data used to pick features, and report the split in the benchmark file. Do not report a random-split correlation as if it were general.

Good for: testing whether a feature helps on local mutation effects, and testing whether a model generalises across studies.
Hard to obtain: access is open, but the data is uneven. Binding datasets dominate (132 of 241 in the repo list), immunogenicity has only 4. Pharmacokinetics is new in FLAb2 and thin. Do not expect FLAb to give a clean viscosity or HIC training set.

Verdict for v2: use now as a second benchmark, after Jain. Pick one small FLAb aggregation or thermostability dataset, test v2 features on it with a parent-held-out split, and report the result even if it is near zero. That is more honest than fitting to Jain alone. Do not train a large model on FLAb and claim it predicts general developability.

### 4.3 Jain 137

What it is: 137 antibodies in advanced clinical stages, including 48 approved for therapeutic use at the start of the project, collected and expressed as isotype-matched IgG1, then tested in 12 biophysical assays. The paper defines empirical limits of drug-like behaviour from the distributions.

Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC5293111/

Assays: expression titer, purity, thermal stability (Tm), aggregation, hydrophobicity (HIC), self-association (AC-SINS, SGAC-SINS, SMAC, CIC), polyreactivity (ELISA, PSR, BVP), and related measures. The exact 12 assays and their units are in the paper supplement.

Access: PNAS supplement files SD01 (metadata), SD02 (sequences), SD03 (biophysical data). Those file names are from a Hugging Face dataset page that reproduces the Jain data. Source: https://huggingface.co/datasets/hugging-science/jain-clinical-antibody-polyreactivity

Licence: the PNAS paper is open access. The supplement licence was not verified here. Cite Jain et al. 2017, PNAS 114(5):944-949, and do not redistribute the supplement files as if they were v2's own data.

Limits, stated plainly: 137 is small. All 137 already reached Phase 2 or approval, so the set has survivor bias. It has no failed antibodies that never reached Phase 2. It has no binding data for a new target. A model that fits Jain well may still fail on a new antibody. The v1 benchmark already shows this: total score Spearman near zero on every assay, even though top-10-percent enrichment is 1.37x.

Good for: benchmarking, sanity checks, and defining "good" thresholds from clinical-stage distributions. That is how v1 uses it, and that use is correct.
Hard to obtain: nothing hard; the supplement is public. The hard part is not overfitting to it.

Verdict for v2: keep as the primary benchmark, do not use as a training set. Keep the v1 "good" definition (HIC under 10 minutes and AC-SINS under 5 nm) fixed, or change it only with a written reason before scoring. Report per-assay Spearman, not just enrichment. Add a similarity split (already in v1: 135 groups at 90 percent VH identity, so almost every antibody is its own group) and a second benchmark from FLAb or PROPHET-Ab, so a v2 gain has to survive outside Jain.

### 4.4 Thera-SAbDab

What it is: all antibody and nanobody therapeutics recognised by WHO, with any corresponding structures in SAbDab matched by near-exact or exact variable domain sequence. Each therapeutic page lists structural coverage, alignments showing where near-matches differ, and metadata such as target and investigated conditions.

Source: https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/search/

Size: 461 unique molecules as of 5 August 2019, in the original paper. The current site lists a spreadsheet download as "last list - PL132" in xlsx and csv. Do not quote 461 as the current size. The current count was not verified here. Unverified.

Access: web search by therapeutic name, metadata, or variable domain sequence. Download a spreadsheet of all therapeutic sequences and structures. Updated weekly, synchronised with SAbDab, per the paper.

Licence: the paper is CC BY. The site licence for the spreadsheet was not verified here. Unverified.

Good for: a clean list of therapeutic sequences to use as a reference distribution (for example, for TAP-style cutoffs, humanness, and CDR length). It is better than Jain for that job, because it is larger and is the therapeutic set itself, not a 137-antibody subset.
Hard to obtain: nothing hard about access. The hard part is keeping the list current and recording which PL list was used.

Verdict for v2: use now as the reference set. Download the current PL spreadsheet, record the PL number and date, and use it to set humanness and CDR length distributions. Do not use it as a labelled developability training set, because it has no assay labels.

### 4.5 OAS, Observed Antibody Space

What it is: the largest public database of cleaned, annotated antibody sequences from next-generation sequencing studies, maintained by OPIG. It holds unpaired and paired sequences, with nucleotide and amino acid for every sequence, plus V, D, J calls and other annotations.

Size: over 1 billion unique antibody sequences from over 80 studies, per the OAS site. A Hugging Face mirror of OAS-unpaired lists 2.43 billion sequences in 15,568 files on the original server, converted to 4,030 Parquet files, 2.45 TB on disk, with 2.07 billion heavy and 357 million light sequences. Those numbers describe different snapshots and counts (unique vs total), so do not quote one as "the size of OAS" without saying which snapshot. Sources: https://opig.stats.ox.ac.uk/webapps/oas and https://huggingface.co/blog/ConvergeBio/oas-unpaired-huggingface-cdc-xet

Access: bulk download via a shell script of wget commands, or search and filter by species, isotype, chain type, and other metadata. Full download can exceed 700 GB, per the OAS documentation page. The Hugging Face mirror can be streamed without downloading everything.

Licence: CC-BY 4.0, per the OAS site.

Good for: pretraining antibody language models, building a humanness reference (for example OASis 9-mer frequencies), and checking how common a sequence pattern is in natural repertoires.
Hard to obtain: the full set is too large for a student laptop. Do not download all of OAS. Download one small filtered subset (for example human, naive, heavy chain, one study) and record the study and filters. OAS has no developability labels, so it cannot train a HIC or viscosity model on its own.

Verdict for v2: use now, but only a small filtered subset, for humanness. Do not download the full corpus. If a humanness score needs a large reference, use BioPhi OASis or a small OAS subset, and state the subset size and filters in the benchmark file.

### 4.6 PROPHET-Ab, also called GDPa1

What it is: a high-throughput platform for biophysical antibody developability assessment, built to generate large datasets for AI and ML training. It reports data on 246 antibodies (106 approved, 135 clinical-stage, 5 preregistration or withdrawn) across 10 developability assays, in tidy data format suitable for ML. Assays include expression titer, purity, monomer content, thermostability, hydrophobicity, polyreactivity, self-association, and heparin binding.

Sources: https://www.tandfonline.com/doi/abs/10.1080/19420862.2025.2593055@10.1080/tfocoll.2023.0.issue-biologics-developability and https://huggingface.co/blog/cgeorgiaw/gdp

Access: Hugging Face, GDPa1. The dataset is gated: it requires agreement to share contact information before file access, per a secondary audit. Its dataset licence is CC BY 4.0 with stated restrictions, per the same secondary audit. That audit also notes the exact restriction text in the repo was gated and not independently verified. So do not download PROPHET-Ab programmatically without reading the terms and giving the contact information the host asks for. The repo is at ginkgobioworks/prophet_ab on GitHub for code and thresholds, but the data itself is on Hugging Face.

Good for: a second, larger, assay-consistent benchmark. It is more standardised than Jain, because the same platform ran all 10 assays. It is the best next benchmark after Jain for v2, if access is granted.
Hard to obtain: gated access, and the 246 antibodies overlap with Jain (a 20-antibody comparison subset is documented, per the secondary audit). That overlap means PROPHET-Ab is not a fully independent test if Jain was used to pick features. Record the overlap and exclude overlapping antibodies from a "held-out" claim, or state the overlap plainly.

Verdict for v2: use later as a second benchmark, after reading the gated terms. Do not use it as a training set for a large model; 246 is still small. Use it to check whether a v2 feature that helps on Jain also helps on PROPHET-Ab. If access is not granted, skip it and use a FLAb dataset instead.

### 4.7 DOTAD, Database Of Therapeutic Antibody Developability

What it is: a database dedicated to therapeutic antibody developability. It aggregates therapeutic antibody sequences with experimental and predicted developability attributes, clinical status, structural identifiers, and immunogenicity rates.

Size: as of December 2023, about tens of thousands of sequences, of which around 1,000 have been approved for clinical trials or have received INN names, and about 3,500 experimental physicochemical data points. Source: https://i.uestc.edu.cn/DOTAD/

Access: free at the DOTAD site, with search, browse, and download pages for five tables. Source: https://i.uestc.edu.cn/DOTAD/help.html

Licence: no licence was stated on the pages read here. Unverified. A secondary audit notes an academic and non-commercial reuse note, with underlying source terms applying. Verify before reuse.

Good for: lookup and hypothesis generation. For example, find a therapeutic antibody, see its reported assays and predicted properties in one place, and check clinical status.
Hard to obtain: access is open, but the labels are mixed. A 2026 review states DOTAD is more useful for curation, contextualisation, and hypothesis generation than for naive supervised training, because experimental and predicted attributes should not be treated as equivalent training targets. Source: https://academic.oup.com/abt/article/9/4/508/8748294?login=false

Verdict for v2: use later for lookup only. Do not train on DOTAD without separating experimental from predicted labels, and do not quote a DOTAD predicted score as if it were measured.

### Table for section 4

| Dataset | What it is | Size and access | Licence | Verdict for v2 |
|---|---|---|---|---|
| SAbDab2 | Curated antibody structures from PDB, IMGT numbered, weekly updates | Live API 22,671 instances (Oct 2026 secondary); Zenodo ML release 16,415 structures, 5,556 unique Abs; public API, no key | CC-BY 4.0 | Use now as reference; use shipped ML splits if structure is tested |
| FLAb | Mutational fitness landscapes, 6 properties | 13,384 measurements, 17 scans; GitHub CSVs | Per-dataset licences, check each one | Use now as second benchmark, one small dataset, parent-held-out split |
| FLAb2 | Expanded FLAb, 7 properties, 30-model benchmark | Over 4M antibodies, 32 studies; GitHub and Patterns paper; 80 percent of models fail significant correlation | Per-dataset licences, check each one | Use now as the honest benchmark; do not claim general prediction from it |
| Jain 137 | 137 clinical-stage Abs, 12 biophysical assays | 137, 48 approved at start; PNAS supplement SD01 to SD03 | Paper open access; supplement licence not verified | Keep as primary benchmark; do not train on it |
| Thera-SAbDab | WHO therapeutics plus SAbDab structure matches | 461 unique molecules in 2019 paper; current PL132 spreadsheet, current count not verified; web download | Paper CC BY; spreadsheet licence not verified | Use now as reference distribution for humanness and CDR length |
| OAS | Cleaned repertoire sequences, unpaired and paired | Over 1B unique, over 80 studies; full download over 700 GB; HF mirror 2.43B seqs, 2.45 TB | CC-BY 4.0 | Use now only as a small filtered subset for humanness; do not download full corpus |
| PROPHET-Ab / GDPa1 | Standardised 10-assay panel, tidy data for ML | 246 Abs (106 approved, 135 clinical, 5 prereg or withdrawn); Hugging Face, gated | CC BY 4.0 with restrictions per secondary audit; exact terms gated, verify | Use later as second benchmark, after reading gated terms; account for Jain overlap |
| DOTAD | Therapeutic antibody developability aggregator, experimental plus predicted | Tens of thousands of seqs, about 1,000 INN or clinical, about 3,500 experimental points (Dec 2023); free web download | Not stated in pages read; academic and non-commercial note per secondary audit, verify | Use later for lookup only; do not train on mixed labels |

## 5. Multi-objective ranking: why one total score washes out trade-offs

### 5.1 The problem with one total score

A total score adds good and bad together and hides the reason. If charge helps HIC and hurts AC-SINS, a total score that rewards charge in one term and punishes it in another will cancel out. That is exactly what v1 shows: per-assay Spearman near zero, even though individual features have real per-assay signal.

A 2026 review states the point generally: properties are highly interdependent, optimising one attribute often degrades others, resulting in complex Pareto fronts where the goal is to identify sets of nondominated candidates balancing multiple objectives rather than a single best molecule. Source: https://academic.oup.com/abt/article/9/4/508/8748294?login=false

A Springer Nature community post on multi-objective antibody optimisation makes the same point with affinity and specificity: selecting only for the best affinity or the best specificity is problematic, because the best affinity antibodies are likely to have poor specificity, and vice versa. The method it describes identifies clones at the Pareto frontier that are co-optimal for both properties. Source: https://communities.springernature.com/posts/enabling-multi-objective-antibody-optimization?badge_id=nature-communications

A related point is ordering, not just trade-offs. A PropertyDAG paper notes that some properties must pass before others can even be measured: an antibody must first express in live cell culture, and if it does not express in viable amounts, it cannot be assayed for potency and developability downstream. Source: https://arxiv.org/html/2210.04096v1 That is a hierarchy (expression, then affinity, then developability), not a flat sum.

### 5.2 What Pareto ranking means, in plain words

A candidate is Pareto-optimal (also called nondominated) if no other candidate is better than it on every objective and strictly better on at least one. The set of all such candidates is the Pareto frontier, or front.

Example with two objectives, lower is better for both:

- Candidate A: HIC 8 min, AC-SINS 6 nm.
- Candidate B: HIC 12 min, AC-SINS 2 nm.
- Candidate C: HIC 13 min, AC-SINS 7 nm.

A and B are both on the frontier: A wins on HIC, B wins on AC-SINS, neither dominates the other. C is dominated by both A and B (worse on both), so C is not on the frontier. A single total score would rank A vs B by an arbitrary weight, and hide that they are different kinds of good.

Pareto rank is then: front 1 is the nondominated set, front 2 is the nondominated set after removing front 1, and so on. That is non-dominated sorting. It is simple to implement in pure Python, needs no extra library, and works on any number of objectives. It does not need a GPU or a paid API.

A concrete antibody example from a named source was not found in the searches for this file. No source in this research gives a named antibody pair where one wins on HIC and the other wins on AC-SINS with numbers. So no named example is given here. The concrete example that is supported is from v1 itself, in `results/benchmark.md`: Fv net charge helps HIC (rho -0.291) and hurts AC-SINS (rho +0.325). That is a real trade-off in the Jain 137 data, and it is the reason v2 should show charge as a trade-off, not hide it in a total.

A commercial platform page also describes Pareto ranking across binding affinity, developability composite, and CHO expression yield, and says affinity and developability are competing objectives. Source: https://www.genoluxo.com/platform.html That is a vendor page, not a paper, so treat its claim as marketing, not evidence. It is useful only as an example that vendors already sell Pareto shortlists.

### 5.3 What v2 should do instead of one total score

Keep the total score only as a rough ordering aid, and label it as such. The main output should be:

1. Separate scores per axis, each with its own direction (lower is better, or higher is better) and its own clinical-stage cutoff where one exists.
2. A Pareto front number per candidate, computed from a small set of axes. Suggested axes for v2: aggregation risk, solubility, self-association risk, charge patch risk, CDR-H3 length risk, and humanness. That is six axes. Do not use more axes than the data can support; with 137 antibodies, six axes is already a lot.
3. Hard flags that remove a candidate from front 1, even if it is Pareto-optimal. For example: a red TAP-style flag, a chemical liability in CDR-H3, or a humanness score far below the therapeutic distribution. A flag is a veto, not a weight.
4. A short human-readable reason per candidate: "wins on HIC, loses on AC-SINS, likely because Fv net charge is high". That reason is more useful than a rank number.
5. A dominance count: how many candidates dominate this one, and on which axes. That tells a human whether a candidate is close to the frontier or far from it.

Do not do Bayesian optimisation in v2. It is the right tool for active learning (pick the next experiment), but v2 is triage (rank a fixed list). Pareto sorting plus flags is enough, and it is explainable.

### Table for section 5

| Approach | What it does | Open or commercial | CPU runnable | Verdict for v2 |
|---|---|---|---|---|
| Single total score | Adds all axes into one number | Not a tool, a design choice | Yes, trivial | Keep only as a rough aid, label it as such, do not use it to drop candidates |
| Pareto frontier, non-dominated sorting | Keeps candidates that are not beaten on every axis; ranks by front number | Standard algorithm, implement in pure Python | Yes, trivial for hundreds of candidates | Use now as the main ranking in v2 |
| Hard flags and vetoes | Removes or warns on a candidate for a red flag, regardless of total score | Design choice, TAP-style cutoffs | Yes | Use now; a red flag is a veto, not a weight |
| Bayesian optimisation, PropertyDAG | Picks the next experiment by balancing exploration and exploitation, with property ordering | Research method, code in papers, not a single pip package | Yes for small problems, but needs a model per objective | Skip for v2 triage; revisit only for active learning later |
| Vendor Pareto shortlist (Genolux page) | Sells a Pareto shortlist across affinity, developability, and yield | Commercial vendor page, not a paper | Not applicable | Do not copy the vendor claim; copy the idea (show the frontier) |

## 6. Competitors: Chai Discovery, and what a small team can copy

### 6.1 What Chai Discovery does

Chai Discovery is a San Francisco AI drug design startup, founded in March 2024. It builds large foundation models for molecular structure prediction and for designing new antibodies from scratch.

- Chai-1 (September 2024): predicts 3D structure of proteins, small molecules, DNA, RNA, and covalent modifications in one system. It was released with open code and weights, first under a research-only licence, then relicensed under Apache 2.0 in November 2024 for both code and weights, including commercial drug discovery. Source: https://proteiniq.io/guides/alphafold-license-commercial-use and https://aiwiki.ai/wiki/chai_1
- Chai-2 (June 2025): designs antibodies de novo, from scratch, with no prior binder for the target. It is a multimodal generative model that integrates all-atom structure prediction with sequence generation. It supports IgG, scFv, VHH, and miniproteins, plus bispecific and ADC formats, per secondary summaries.
- Chai-3 (2026): disclosed in 2026, positioned across enterprise pharma collaborations. No open release was found in the searches for this file.

Chai-2 is closed. Its code and weights are not publicly released. The public GitHub repo `chaidiscovery/chai-lab` hosts Chai-1 under Apache 2.0, not Chai-2. Commercial access runs through Chai's enterprise form, and academic researchers can register interest for limited non-commercial access. Source: https://proteiniq.io/guides/what-is-chai-2

### 6.2 Funding and hit rate claims, with the disagreement shown

Funding numbers differ across secondary sources. Do not quote a single total as settled.

- A secondary report dated after July 2026 says: Series C $400 million on 14 July 2026 at $3.8 billion valuation, led by Index Ventures, with Kleiner Perkins, Sequoia Capital, and Dimension, plus new participation from Bain Capital Ventures, Battery Ventures, Baillie Gifford, BDT and MSD, Sapphire Ventures, and Avra Capital, plus continued backing from OpenAI, Thrive Capital, Oak HC/FT, Menlo Ventures, and General Catalyst. It says total funding past $600 million over about 22 months, following a $30 million seed, a $70 million Series A in August 2025 at $550 million valuation, and a $130 million Series B in December 2025. Source: https://intuitionlabs.ai/articles/chai-discovery-series-c-valuation
- A company database page says total raised $625 million, with the same Series C $400 million at $3.8 billion, Series B $130 million at $1.3 billion, and Series A $70 million. Source: https://www.fobi.com/synthetic-biology/companies/chai-discovery That page was in the search results for the Chai query; the total differs from the $600 million figure above by $25 million. The difference was not resolved here. Unverified: which total is correct, and whether a later round changes it.
- Partnerships reported in the same secondary report: Eli Lilly in January 2026, Pfizer in June 2026, Novartis and argenx in July 2026, with financial terms not disclosed. A second secondary page adds Bristol Myers Squibb, GSK, and Roche across the year. Source: https://octallium.com/articles/chai-discovery-designing-molecules-like-engineering/ Terms were not disclosed in the sources read. Unverified: deal values and scope.

Hit rate claims:

- Chai's July 2025 bioRxiv preprint, a company-authored, non-peer-reviewed preprint, reports a 16 percent hit rate in fully de novo antibody design against 52 diverse targets, with at most 20 designs per target, and at least one binder for half the targets in a single experimental round. Source for the 16 percent and 52-target figures: https://intuitionlabs.ai/articles/chai-discovery-series-c-valuation and https://octallium.com/articles/chai-discovery-designing-molecules-like-engineering/
- A second secondary page describes the Chai-2 hit rate as close to 20 percent, citing PharmExec coverage of the Pfizer agreement. Source: https://intuitionlabs.ai/articles/chai-discovery-series-c-valuation The 16 percent vs close to 20 percent discrepancy was flagged in that source and not resolved here. Do not quote "20 percent" as the preprint number.
- The preprint authors disclose they are Chai employees who may hold Chai shares. Results await independent replication, per the same secondary report.
- A third secondary summary says Chai-2 achieves an average hit rate of 15 percent to 20 percent, and that traditional methods are often below 0.1 percent. Source: https://www.vcbeathealth.com/article/31948 That range is a secondary summary, not the preprint itself.
- Chai-3 is reported in a secondary page as roughly doubling Chai-2's antibody design success rate by the company's own account. Source: https://www.mindwalkai.com/blog/state-of-protein-structure-prediction-2026 That is a company claim reported second-hand. Unverified, and no independent replication was found here.

Plain reading: a hit rate means the share of designed molecules that bind the target when tested in the lab. It does not mean the binder becomes a safe, manufacturable drug. Binding is the first step. Developability, safety, manufacturing, and trials still follow, and they take conventional development time. A 16 percent binding hit rate is high compared with random screening, but it says nothing about HIC, viscosity, or immunogenicity for those binders.

### 6.3 What Chai does differently from ImmunitoAI

|  | Chai Discovery | ImmunitoAI Triage Ranker v2 |
|---|---|---|
| Job | Generate new antibodies from scratch against a target, then test them in the lab | Rank existing antibody candidates by developability risk, before lab work |
| Input | Target antigen structure or sequence, plus a chosen epitope | Heavy and light variable sequences for candidates that already exist |
| Output | Up to 20 new designs per target, with structures | A ranked list with per-axis scores, Pareto front, and flags |
| Wet lab | Yes, in-house and partner labs, with experimental validation in the loop | No wet lab in v2; all scores are computational |
| Model | Large generative foundation model (Chai-2, Chai-3, closed) | Small, open, CPU models plus plain Python features |
| Data | Proprietary plus public, with partner pharma data in collaborations | Public data only: Jain, FLAb, Thera-SAbDab, OAS subset, SAbDab2 |
| Business | Platform licensing to pharma, plus research partnerships | Triage tool, not a drug pipeline; no claim to design a drug |

ImmunitoAI should not claim to compete with Chai on generation. It competes on a different job: honest, explainable triage of candidates a human already has, with sources and trade-offs shown.

### 6.4 What a small team can realistically copy vs not copy

Can copy now, with no GPU and no paid API:

- Open structure prediction for triage: Chai-1 is Apache 2.0 and pip-installable as `chai_lab`, but it is a general structure predictor, not an antibody triage tool. For v2, IgFold or ABodyBuilder2 is a better fit than Chai-1, because they are antibody-specific and smaller. Copy the idea (open weights, pip install, fast structure for a shortlist), not the model itself.
- Pareto shortlists and per-axis scores: copy the output shape, not the vendor claim.
- Honest benchmarking: report per-assay correlation and a held-out split, not just a hit rate. Chai's hit rate is a company preprint; v2 should not copy that style of reporting. Report the FLAb2 lesson instead: most models fail on developability, so a near-zero result is a real result.
- Small language model embeddings: AntiBERTy 26M and ESM-2 35M are copyable on CPU. Chai's large generative model is not.

Cannot copy, and should not try in v2:

- De novo antibody generation with a 16 percent wet-lab hit rate. That needs a large generative model, a wet lab, and partner data. No open Chai-2 weights exist to copy.
- Large-scale experimental validation. Chai tests up to 20 designs per target in the lab. v2 has no lab.
- Pharma partnerships and proprietary data. Chai's Lilly, Pfizer, Novartis, and argenx agreements involve training on partner data and exclusive models. A student team cannot replicate that, and should not claim to.
- Chai-3. Closed, enterprise-only, no public price or download found. Skip.

### Table for section 6

| Item | What it is | Open or commercial | CPU runnable | Verdict for v2 |
|---|---|---|---|---|
| Chai-1 | General biomolecular structure prediction, MSA-optional | Apache 2.0, code and weights, pip install chai_lab | Needs GPU for practical use; not a CPU triage tool | Skip as a model; copy the open-weights idea only |
| Chai-2 | De novo antibody design, generative, up to 20 designs per target, 16 percent hit rate in company preprint on 52 targets | Closed weights, enterprise or gated academic access, no public price found | No, large generative model, GPU and lab needed | Do not copy; cannot be installed here |
| Chai-3 | Successor to Chai-2, disclosed 2026, pharma collaborations | Closed, enterprise only per secondary pages | No | Skip |
| Chai funding | Seed $30M, Series A $70M Aug 2025, Series B $130M Dec 2025, Series C $400M Jul 2026 at $3.8B valuation; total $600M vs $625M across secondary sources, unresolved | Company funding, not a tool | Not applicable | Note only; do not use funding as evidence of accuracy |

## 7. ANARCI antibody numbering

### 7.1 What ANARCI does

ANARCI (Antibody Numbering and Antigen Receptor ClassIfication) numbers antibody and T-cell receptor variable domain sequences in a chosen scheme (IMGT, Kabat, Chothia, and others), identifies chain type (heavy, kappa, lambda, VHH, TCR chains), and finds CDRs by the scheme definition. It aligns the sequence to hidden Markov models (HMMs) built from IMGT germline V and J genes, then applies the requested numbering.

That is why it matters for v2: v1 missed CDR-H3 in 15 of 137. A correct numbering step should find CDR-H3 by position in the numbered alignment, not by a regex on the raw sequence. It should also give framework and CDR boundaries that are consistent across antibodies, so charge and hydrophobicity can be computed per region (CDR vs framework vs Fv) instead of over the whole chain.

A warning from the ANARCI docs, repeated in secondary guides: ANARCI uses alignment to species V and J germlines to determine species for numbering purposes, but the authors do not recommend using ANARCI as a primary species annotation tool. The species call is the closest germline, not an annotation. A humanised antibody reports as human because its frameworks are human, which says nothing about its CDRs. Source: https://pypi.org/project/ANARCI/

### 7.2 How to install ANARCI

The original ANARCI:

- PyPI page: https://pypi.org/project/ANARCI/
- Install steps from the PyPI page: install Biopython and HMMER first, then install ANARCI from source. The page gives conda commands: `conda install -c conda-forge biopython -y`, then `conda install -c bioconda hmmer=3.3.2 -y`, then `cd ANARCI` and `python setup.py install`.
- Command line: `ANARCI -i antibody.fasta --scheme imgt --outfile numbered.txt`, or `ANARCI -i EVQL... --scheme kabat` for a single sequence.
- Python: `from anarci import run_anarci`, then `numbering, details, hits = run_anarci([("H", sequence)])` (check the exact API in the repo README before use; the function signature was not verified by running it here).

The hard dependency is HMMER. ANARCI needs `hmmscan` on PATH. Without it, ANARCI imports and then fails at run time, per a secondary guide. Source: https://www.skillhub.club/skills/k-dense-ai-drug-discovery-agent-skills-antibody-engineering-f0f4d90038

On this VM, `hmmscan` was not found, and `anarci` is not installed. That was checked on 3 December 2026. So ANARCI is not ready to use here until HMMER is installed. On Linux, install HMMER via conda (`conda install -c bioconda hmmer=3.3.2`) or via the system package manager. On Windows, HMMER is the awkward part; conda is the usual route. No HMMER install was attempted for this research.

Licence: no licence was stated on the PyPI page read here. Unverified. Check the GitHub repo licence (oxpig/ANARCI) before reuse.

Python version: the original ANARCI was written for older Python. It may need a separate environment on Python 3.12. That was not tested here. Unverified.

### 7.3 ANARCII, the successor

ANARCII is a generalised language model for antigen receptor numbering. It replaces the HMM step with a language model.

- PyPI: https://pypi.org/project/anarcii/2.0.4/
- Install: `pip install anarcii`. Version 2.0.4, wheel 17.6 MB, dated 15 December 2025, per PyPI.
- Web tool: https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/sabpred/anarcii/ (that URL is from the PyPI page text; check it in a browser before use).
- No HMMER needed, per the design (language model, not HMMER). That is the main install advantage over ANARCI.
- Licence and Python version were not stated on the PyPI page read here. Unverified. Check the repo before use.

Verdict: ANARCII is the better first try for v2, because it is pip-installable and has no HMMER dependency. But it is newer and larger (17.6 MB wheel), and it was not installed or run here. Test ANARCII first on the 15 Jain antibodies where v1 missed CDR-H3. If it finds CDR-H3 for all or most of them, keep it. If it fails, fall back to ANARCI with HMMER.

### 7.4 Alternatives if install fails

If ANARCI and ANARCII both fail to install, do not stop v2. Use these in order:

1. SAbPred web server (OPIG): ANARCI and ANARCII are both available as web tools there. Use by hand for a small set, not in bulk code. Unverified: whether the web tool has a batch mode or API.
2. SAbDab2 already numbered data: SAbDab2 ships IMGT numbering and CDRs for everything it holds. For Jain antibodies that have a structure in SAbDab2, copy the CDR boundaries from SAbDab2 instead of numbering from scratch. That only helps for antibodies with a known structure.
3. AbNumber: a friendlier Python API over ANARCI, for regions, slicing, alignment, and CDR grafting. Install: `pip install abnumber`. It depends on Biopython, pandas, and anarcii. It is Unix and macOS only, not Windows, because of the HMMER dependency. Maintenance is aging: last release 2025-05-19, version 0.4.4, per a secondary package page. Source: https://skillfed.io/packages/abnumber.md It does not remove the ANARCI dependency; it wraps it. So it is not a fallback if ANARCI itself fails. Use it only if ANARCI works and the API is easier.
4. Local fallback in v2 code: keep a simple, labelled fallback that finds CDR-H3 by conserved framework anchors (for example, the conserved Cys before CDR-H3 and the conserved Trp after it, in IMGT positions). This is a heuristic, not numbering. It will be wrong on some antibodies. Label its output as "heuristic CDR-H3, not ANARCI" and count how often it disagrees with ANARCII on a test set. Do not present heuristic CDRs as numbered CDRs.
5. BioPhi: for humanness, not numbering, but relevant because it uses OASis and Sapiens. It is MIT, per a secondary licence review. Source: https://www.ranomics.com/downloads/developability-guide.pdf That is secondary. Verify in the BioPhi repo before use.

Do not use a regex that looks for "CDR-H3" in the raw sequence and gives up after a fixed length. That is what v1 effectively did, and it missed 15 of 137.

### Table for section 7

| Tool | What it does | Open or commercial | CPU runnable | Verdict for v2 |
|---|---|---|---|---|
| ANARCI | HMM-based numbering in IMGT, Kabat, Chothia, etc., chain ID, CDR finding | Open code; licence not stated on PyPI page read, verify in repo; needs HMMER hmmscan | Yes, CPU, but needs HMMER installed; hmmscan not found on this VM | Use as fallback if ANARCII fails; install HMMER via conda first |
| ANARCII | Language-model numbering, successor to ANARCI, no HMMER | pip install anarcii, version 2.0.4, 17.6 MB wheel; licence not stated, verify | Yes, CPU plausible, no HMMER; not installed or run here | Use now, first try; test on the 15 Jain CDR-H3 misses |
| AbNumber | Friendly Python API over ANARCI: regions, slicing, alignment, CDR grafting | MIT, pip install abnumber, Unix and macOS only, aging maintenance (last release 2025-05-19) | Yes, but still needs ANARCI underneath | Use later only if ANARCI works and the API helps; not a fallback |
| SAbPred web ANARCI / ANARCII | Web numbering, no install | Free web tool, OPIG | Web only | Use by hand for spot checks |
| Local heuristic CDR finder | Finds CDR-H3 by conserved anchors, labelled as heuristic | v2 own code, no licence issue | Yes, pure Python | Use only as a labelled fallback, with disagreement count vs ANARCII |

## 8. Humanness, the missing v1 axis

v1 omitted humanness. That is a gap, because immunogenicity risk is a developability axis, and human vs non-human framework is a first check.

Options found:

- OASis: a humanness score from OAS, using 9-mer peptide frequencies. It gives a median score and tiers. It is the reference open implementation for repertoire-based humanness, built on OAS, per a secondary licence review. The BioPhi package implements OASis and Sapiens, and is listed as MIT in that secondary review. Source: https://www.ranomics.com/downloads/developability-guide.pdf That is secondary; verify in the BioPhi repo.
- T20: a score that ranks sequences by similarity to a query, then averages the identity percentages of the top 20 matches. For framework, it excludes CDRs and focuses on framework similarity. It is a BLAST-inspired method. Source for the T20 definition: https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs42256-025-01120-9/MediaObjects/42256_2025_1120_MOESM1_ESM.pdf That is a supplementary file; check the main paper before quoting T20 as a standard.
- AbNatiV: a deep learning tool for nativeness, using a vector-quantized variational auto-encoder trained on curated native immune repertoires. It gives an overall nativeness score and a residue-level profile that can guide engineering. It can assess humanness and VHH nativeness separately. It is available as downloadable software and as a webserver. Source: https://boa.unimib.it/bitstream/10281/524940/1/Ramon-2024-Nature%20Machine%20Intelligence-VoR.pdf Licence: GPL-3.0, per a secondary protocol page that lists AbNatiV 1.0, 2024, GPL-3.0, free. Source: https://en.bio-protocol.org/en/bpdetail?id=5816&type=0&pos=b That is secondary; verify in the AbNatiV repo. GPL-3.0 matters for a product: check what it requires before shipping AbNatiV output as part of a commercial tool.
- Hu-mAb, Sapiens, SelfPAD: other humanness models. SelfPAD is reported in a secondary review as outperforming AbNatiV, OASis, and Hu-mAb on patent and therapeutic test sets. Source: https://liner.com/review/improving-antibody-humanness-prediction-using-patent-data That is a secondary review of an ICML paper, not the paper itself. Do not quote SelfPAD numbers as settled without reading the paper.

What humanness cannot do: a high humanness score does not prove low immunogenicity. It proves the sequence looks like human sequences in the reference set. Anti-drug antibodies, T-cell epitopes, and aggregation can still cause immunogenicity. Report humanness as "looks human", not as "safe".

Verdict for v2: use now, but simple. Start with a local germline identity score: for each framework region, find the closest human germline V gene (from a small human germline set, for example IMGT human germlines) and report percent identity. That is a T20-style idea, simplified to top-1 germline, and it needs no model. If BioPhi OASis installs cleanly, add OASis as a second humanness score and compare the two on Thera-SAbDab therapeutics vs mouse antibodies. Do not add AbNatiV in v2 unless the GPL-3.0 terms are checked and the install works; it is a later step, not a day-one step.

### Table for section 8

| Tool | What it does | Open or commercial | CPU runnable | Verdict for v2 |
|---|---|---|---|---|
| Local germline identity | Percent identity of framework to closest human germline V gene | v2 own code, needs a human germline set | Yes, pure Python | Use now as the first humanness proxy |
| BioPhi OASis | 9-mer frequency humanness from OAS, median and tiers | MIT per secondary review, verify in repo | Yes, CPU plausible, not verified here | Integrate later if install works; compare with germline identity |
| T20 | Average identity of top 20 closest sequences, framework only | Method in papers; no single pip package verified here | Yes in principle, needs a reference database | Skip as a separate tool; copy the idea in the local germline score |
| AbNatiV | Deep learning nativeness score, overall plus per-residue, human and VHH | GPL-3.0 per secondary page, verify; downloadable plus webserver | Needs torch; CPU plausible, not verified here | Integrate later, after licence check; not day-one |
| SelfPAD | Humanness from patent data, reported as beating AbNatiV and OASis in secondary review | Not verified here; check paper and code | Not verified | Skip; do not quote secondary numbers as settled |

## 9. What v2 should actually build, in order

This is a plan, not a promise. Each step has a test that must pass before the next step starts.

Step 1: Fix numbering. Install ANARCII first. Test on the 15 Jain antibodies where v1 missed CDR-H3, plus 20 random Jain antibodies. Pass if CDR-H3 is found for at least 135 of 137, and the CDR lengths match the Jain supplement where available. If ANARCII fails, install ANARCI plus HMMER via conda. If both fail, use the labelled heuristic fallback and record the disagreement rate.

Step 2: Add humanness. Local germline identity on framework regions, using Thera-SAbDab as the reference distribution. Pass if approved therapeutics score higher than mouse antibodies in a small test, and the score is stable across the Jain set. Do not tune the score to Jain.

Step 3: Replace the single total score with Pareto ranking plus flags. Keep the v1 per-axis scores, add humanness, and compute Pareto fronts on six axes: aggregation, solubility, self-association, charge patch, CDR-H3 length, humanness. Keep the total score only as a secondary ordering aid, labelled as such. Pass if the output shows the charge trade-off explicitly (a candidate that wins on HIC and loses on AC-SINS is shown as such, not hidden).

Step 4: Add one learned feature, tested honestly. Try AntiBERTy embeddings (26M) and ESM-2 35M, one at a time, as a single scalar (mean masked log-likelihood) plus optional mean-pooled embeddings with ridge regression. Train only on a FLAb dataset, test on Jain and on a different FLAb study, with a parent-held-out split. Pass only if the feature helps on both test sets, not just on Jain. If it helps on neither, drop it and keep v2 sequence-only. Do not fit to Jain.

Step 5: Add DeepSP, in a separate environment. Install torch and DeepSP, run it on Jain 137, and compare its SAP and SCM scores against HIC, AC-SINS, and SMAC, per assay, with Spearman. Pass if DeepSP SAP or SCM beats the v1 aggregation proxy on at least one named assay, on a held-out split. If it does not, keep it as an optional report column, not as a ranking axis.

Step 6: Add structure for a shortlist only. Pick IgFold or ABodyBuilder2, whichever installs cleanly. Run it on the top 20 to 50 Pareto front 1 candidates, not on the full list. Compute TAP-style flags (PSH, PPC, PNC, SFvCSP) from the model, plus Aggrescan3D web scores by hand for the top 10. Use the predicted CDR-H3 error as a flag. Pass if the structure flags change the shortlist in a way a human can explain (for example, a candidate drops out because of a surface hydrophobic patch, not because of a total score change).

Step 7: Do not do in v2. Do not train a large model on Jain 137. Do not use ESMFold, AlphaFold 3, SaProt 1.3B, or Chai-2. Do not download full OAS. Do not use DOTAD predicted labels as training labels. Do not use a web tool inside the ranker for bulk scoring.

## 10. Usable now on CPU, with no paid API

This table is the short answer. "Usable now" means: pip-installable or pure Python, small, and no GPU or paid API needed. It does not mean "tested here", except for v1 pure Python, which already runs.

| Tool | Why it is usable now |
|---|---|
| v1 pure Python ranker (scipy only) | Already runs here; keep as the base |
| ANARCII, pip install anarcii | No HMMER, pip install, 17.6 MB wheel, CPU plausible; test on the 15 CDR-H3 misses first |
| AntiBERTy, pip install antiberty | 26M, 104 MB weights, antibody-specific, CPU plausible; needs torch, which is not installed here yet |
| ESM-2 8M and 35M, Hugging Face | Small, CPU plausible, general embeddings; needs torch |
| Local germline identity for humanness | Pure Python, needs only a human germline set |
| Pareto sorting plus flags | Pure Python, no library needed |
| Thera-SAbDab spreadsheet, Jain supplement, FLAb CSVs | Public downloads, small, no API key |
| SAbDab2 API and Zenodo ML splits | Public, no key, CC-BY 4.0 |

## 11. Popular tools that are NOT usable for v2, and why

| Tool | Why not usable for v2 |
|---|---|
| Chai-2 and Chai-3 | Closed weights, enterprise or gated academic access only, no public download or price found; needs a large generative model, GPU, and a wet lab |
| AlphaFold 3 | Weights non-commercial only, commercial via paid Google Cloud allowlist; heavy GPU, MSA and docking limits on CDR-H3, 60 percent docking failure with single-seed sampling in one 2025 study |
| ESMFold | 3B ESM-2 plus folding trunk, GPU-only for practical use, CPU extremely slow per secondary page, not antibody-specific |
| SaProt 650M and 1.3B | Too large for CPU triage (1.3B weights 5.21 GB per secondary page), needs a structure plus Foldseek (GPL-3.0) for full value, not a developability predictor |
| ESM-2 650M, 3B, 15B | Too large and slow for CPU triage; 35M is the largest routine size |
| ThermoMPNN for triage | Needs a PDB and a mutant, predicts ddG only, not whole-antibody developability; needs Python 3.10, this VM has 3.12.3, so it needs a separate env |
| Aggrescan3D standalone as a dependency | Python 2.7 package, needs a PDB, optional FoldX and CABS-flex; use the web server by hand for a shortlist instead |
| CamSol and Protein-Sol as code dependencies | No standalone code found in searches; web-only, so they cannot run inside the ranker |
| TAP as code | No standalone code found; web-only, so copy TAP-style flags, do not call TAP in code |
| Full OAS download | Over 700 GB for the full set, 2.45 TB in the Hugging Face mirror; use a small filtered subset only |
| PROPHET-Ab as a training set | Gated access, 246 antibodies, overlaps Jain; use as a second benchmark later, not as training data |
| DOTAD as a training set | Mixed experimental and predicted labels; use for lookup only |

## 12. Sources

Primary sources are papers, official repos, and official sites. Secondary sources are summaries, model tables, and licence reviews. Secondary numbers are flagged as secondary in the text. Check a secondary number against the paper before quoting it in a report or a pitch.

- TAP paper, PNAS 2019: https://www.pnas.org/doi/10.1073/pnas.1810576116
- TAP thresholds, secondary summary: https://www.tamarind.bio/tools/tap
- CamSol-pH paper: https://academic.oup.com/bib/article/24/2/bbad004/7017367?searchresult=1
- CamSol and CamSol-PTM, secondary summary: https://portal.valencelabs.com/blogs/post/predicting-peptide-solubility-with-camsol-and-camsol-ptm-2-tXhLM1aCk1oww7h
- Aggrescan3D paper: https://academic.oup.com/nar/article/43/W1/W306/2467885?login=false
- Aggrescan3D standalone, PubMed: https://pubmed.ncbi.nlm.nih.gov/30825368/
- Protein-Sol paper: https://academic.oup.com/bioinformatics/article/33/19/3098/3857748
- Protein-Sol, PubMed: https://pubmed.ncbi.nlm.nih.gov/28575391/
- DeepSP paper: https://spj.science.org/doi/10.1016/j.csbj.2024.05.029
- DeepSP licence, secondary review: https://www.ranomics.com/downloads/developability-guide.pdf
- ThermoMPNN paper, PNAS 2024: https://www.pnas.org/doi/abs/10.1073/pnas.2314853121?cookieSet=1
- ThermoMPNN repo README: https://github.com/kuhlman-lab/thermompnn/blob/HEAD/README.md
- ThermoMPNN CPU and Python 3.10 notes, secondary page: https://heurekaskills.com/thermompnn/
- ESM-2 sizes, secondary guide: https://www.bobobk.com/en/esm-model-family-comparison.html
- ESM pretrained list: https://raw.githubusercontent.com/facebookresearch/esm/main/esm/pretrained.py
- AntiBERTy, PyPI: https://pypi.org/project/antiberty/
- AntiBERTy, Hugging Face: https://huggingface.co/jeffruffolo/AntiBERTy
- AntiBERTa paper, Patterns 2022: https://www.cell.com/patterns/fulltext/S2666-3899(22)00132-5
- AntiBERTa, PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC9278504/
- Antibody model table, secondary: https://amulety.readthedocs.io/en/stable/included_models.html
- SaProt preprint: https://www.biorxiv.org/content/biorxiv/early/2024/03/21/2023.10.01.560349.full.pdf
- SaProt, Hugging Face mirror: https://huggingface.co/OneScience-Group/SaProt
- IgFold paper, Nature Communications 2023: https://www.nature.com/articles/s41467-023-38063-x?error=cookies_not_supported&code=325e1262-9282-4c3f-842d-5eb12ef7095d
- IgFold, PyPI: https://pypi.org/project/igfold/0.4.0/
- IgFold, Hugging Face mirror, CPU note: https://huggingface.co/OneScience-Group/IgFold
- ABodyBuilder2 / ImmuneBuilder, PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC10227038/
- ESMFold, secondary model page: https://bio.rodeo/models/esmfold
- ESMFold CPU note, secondary implementation page: https://deepwiki.com/aqlaboratory/insilico_design_pipeline/6.2.1-esmfold-implementation
- AlphaFold3 antibody docking, PubMed: http://pubmed.ncbi.nlm.nih.gov/39975279/?fc=None&ff=20250225131749&v=2.18.0.post9+e462414
- AlphaFold 3 weights terms: https://raw.githubusercontent.com/TACC/alphafold3/main/WEIGHTS_TERMS_OF_USE.md
- AlphaFold licence, secondary guide: https://proteiniq.io/guides/alphafold-license-commercial-use
- Antibody structure and CDR-H3 limits, review: https://academic.oup.com/bib/article/27/4/bbag374/8732927
- SAbDab2 downloads: https://sabdab.opig.stats.ox.ac.uk/downloads
- SAbDab2 Zenodo community: https://zenodo.org/communities/opig
- SAbDab2 summary, secondary page: https://heurekaskills.com/sabdab/
- FLAb2, Patterns 2026: https://www.cell.com/patterns/fulltext/S2666-3899(26)00222-9
- FLAb repo README: https://raw.githubusercontent.com/Graylab/FLAb/main/README.md
- Jain 137, PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC5293111/
- Jain dataset, Hugging Face: https://huggingface.co/datasets/hugging-science/jain-clinical-antibody-polyreactivity
- Thera-SAbDab search: https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/search/
- OAS site: https://opig.stats.ox.ac.uk/webapps/oas
- OAS Hugging Face mirror: https://huggingface.co/blog/ConvergeBio/oas-unpaired-huggingface-cdc-xet
- PROPHET-Ab paper: https://www.tandfonline.com/doi/abs/10.1080/19420862.2025.2593055@10.1080/tfocoll.2023.0.issue-biologics-developability
- PROPHET-Ab / GDPa1, Hugging Face blog: https://huggingface.co/blog/cgeorgiaw/gdp
- DOTAD site: https://i.uestc.edu.cn/DOTAD/
- DOTAD help: https://i.uestc.edu.cn/DOTAD/help.html
- Beyond affinity review, data and Pareto: https://academic.oup.com/abt/article/9/4/508/8748294?login=false
- Multi-objective antibody optimisation, Springer Nature post: https://communities.springernature.com/posts/enabling-multi-objective-antibody-optimization?badge_id=nature-communications
- PropertyDAG, arXiv: https://arxiv.org/html/2210.04096v1
- Genolux Pareto page, vendor: https://www.genoluxo.com/platform.html
- Chai Series C, secondary report: https://intuitionlabs.ai/articles/chai-discovery-series-c-valuation
- Chai Discovery overview, secondary: https://octallium.com/articles/chai-discovery-designing-molecules-like-engineering/
- Chai funding, company database: https://www.fobi.com/synthetic-biology/companies/chai-discovery
- Chai-2 closed status: https://proteiniq.io/guides/what-is-chai-2
- Chai-1 licence, secondary wiki: https://aiwiki.ai/wiki/chai_1
- Chai hit rate range, secondary: https://www.vcbeathealth.com/article/31948
- Chai-3 claim, secondary: https://www.mindwalkai.com/blog/state-of-protein-structure-prediction-2026
- ANARCI, PyPI: https://pypi.org/project/ANARCI/
- ANARCII, PyPI: https://pypi.org/project/anarcii/2.0.4/
- AbNumber, secondary package page: https://skillfed.io/packages/abnumber.md
- ANARCI HMMER note, secondary guide: https://www.skillhub.club/skills/k-dense-ai-drug-discovery-agent-skills-antibody-engineering-f0f4d90038
- AbNatiV paper PDF: https://boa.unimib.it/bitstream/10281/524940/1/Ramon-2024-Nature%20Machine%20Intelligence-VoR.pdf
- AbNatiV licence, secondary protocol page: https://en.bio-protocol.org/en/bpdetail?id=5816&type=0&pos=b
- T20 and OASis definitions, supplementary file: https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs42256-025-01120-9/MediaObjects/42256_2025_1120_MOESM1_ESM.pdf
- SelfPAD, secondary review: https://liner.com/review/improving-antibody-humanness-prediction-using-patent-data
- v1 benchmark, local file: `results/benchmark.md` in this repo

## 13. Open questions for the parent agent or boss

- Is commercial use planned for the ranker, or is v2 academic only? That changes the licence check for IgFold (JHU non-commercial), AlphaFold 3 (non-commercial weights), AbNatiV (GPL-3.0), and CamSol (licensed for industry).
- Can torch be installed in a separate environment on the boss's machine? That decides whether AntiBERTy, ESM-2, DeepSP, and IgFold are real options, or whether v2 stays pure Python.
- Is gated access to PROPHET-Ab / GDPa1 acceptable (contact information shared with Ginkgo)? If not, use FLAb as the second benchmark.
- Which structure tool should be tested first, IgFold or ABodyBuilder2? Pick one, test on the same 10 to 20 antibodies, keep the one that installs cleanly.
- What is the exact human germline set for the humanness proxy? Use IMGT human germlines if available, and record the version.
