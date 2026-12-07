# IgFold v3: install and run attempt

Date: 3 December 2026. CPU only, no GPU, Python 3.12.3, 4 CPUs, 8 GB RAM on the VM.
Status: BLOCKED before install. Nothing was installed and nothing was run.

## What happened

1. Checked PyPI metadata. Latest version is igfold 1.0.1. Older versions run back to 0.0.4. The PyPI page states the code and pre-trained models are made available for non-commercial use under the JHU Academic Software License Agreement, and gives a Johns Hopkins Tech Ventures contact for commercial inquiries.
2. Created a clean venv at /home/hatch/.venvs/igfold (Python 3.12.3, pip 24.0). No packages were installed into it. The v2 venv /home/hatch/.venvs/v2cpu was not touched.
3. Cloned the official repo read-only to results/experiments/igfold/igfold-repo (git clone --depth 1 https://github.com/Graylab/IgFold.git) only to read the licence file. Clone log: results/experiments/igfold/clone.log.
4. Read LICENSE.md by plain reading. Licence confirmed (see below).
5. Stopped. The clone result failed an execution-risk check in this environment, and the check says not to run, install, import, build, or test that content without the user saying to go ahead in plain words. So no pip install of igfold was attempted, no torch install into the new venv was attempted, and no antibody was run. No run was faked. No metric values exist.

## Licence findings

Licence: JHU Academic Software License Agreement, copyright 2022 The Johns Hopkins University.

Key lines from LICENSE.md in the cloned repo:

- "Only a non-exclusive, nontransferable license is granted to Licensee to use the Software for non-commercial purposes. Commercial use of the Software requires a separately executed written license agreement."
- Improvements and derivatives are also for non-commercial purposes only, under the same terms.
- Any publication of results obtained with the software must acknowledge its use by an appropriate citation.
- Rights end automatically if any term is broken. Maryland law governs.

What this means for ImmunitoAI: IgFold can be used for this research experiment, which is non-commercial. It must NOT be used in a commercial product or a paid service, and it must NOT be shipped as part of the ranker for commercial use, unless Johns Hopkins Tech Ventures grants a separate written commercial licence first. The PyPI text adds that non-commercial use is allowed including at commercial entities, but that does not cover commercial use of the tool itself. This matches the v2 note that the licence must be checked before any commercial use.

## Install: not attempted

Exact commands that were planned, but NOT run:

- /home/hatch/.venvs/igfold/bin/pip install torch --index-url https://download.pytorch.org/whl/cpu
- /home/hatch/.venvs/igfold/bin/pip install igfold==1.0.1

IgFold 1.0.1 needs antiberty, biopython, einops, safetensors, and torch>=2.0 (from the v2 notes and PyPI metadata). None of these were installed into the new venv. Torch 2.15.0+cpu and anarcii 2.0.8 already exist in /home/hatch/.venvs/v2cpu, but that venv was not used and nothing was installed into it.

## Run: not attempted

No antibody was run. No time per antibody was measured. The 10 example antibodies in examples/therapeutics.fasta were not predicted. Jain 137 and Jain 2024 were not run. No structure metric was computed, so there are no Spearman rho values, no p values, and no AUC values to compare with v2 (v2 total score AUC 0.522 on Jain 137, Pareto front 1 enrichment 0.78x, 0 good out of 7 on Jain 2024).

## Planned metric, for the rerun

If the run is approved, the planned metric is surface hydrophobic patch area: from the predicted PDB coordinates, take solvent exposed residues (computed from the coordinates with a documented script, no black box score), sum the exposed surface area of hydrophobic residues (A, V, I, L, M, F, W, Y) that sit in one connected surface patch, and report that area in square angstroms plus the largest single patch. Higher patch means higher predicted aggregation risk, so the metric is lower-is-better. It would be validated first on the 10 examples (approved drugs mostly low patch, cetuximab chimeric expected higher), then only if the 10-example run is under about 5 minutes per antibody would it run on Jain 137 and Jain 2024.

## RAM note

At the start of this work, free memory showed only about 566 MB available out of 7.7 GB, with most memory already in use by other processes. IgFold model load plus torch on CPU will need well over that. Even with approval, the run should be tried in a quiet window or after memory frees up, one antibody at a time, with a timeout, and stopped if the machine starts swapping.

## Ship recommendation

No. Do not ship IgFold in v3. There is no measured signal because nothing ran, and the licence bars commercial use without a separate agreement. The only honest outcome of this attempt is the licence finding plus the blocked install.

## What is needed to continue

The user (boss) must say in plain words whether to go ahead with installing and running IgFold despite the execution-risk flag on the cloned repo content. If he says yes, the next steps are: install CPU torch then igfold==1.0.1 into /home/hatch/.venvs/igfold, run one example antibody with a timeout to measure time and memory, then decide on the full 10 and Jain 137. If he says no, IgFold stays out of v3 and this file is the complete record.

## Files

- This report: results/igfold_v3.md
- Machine summary: results/igfold_v3.json
- Clone log and repo copy (read-only, not installed, not run): results/experiments/igfold/clone.log and results/experiments/igfold/igfold-repo/
- No igfold_jain137.csv was produced, because no metric values exist.
- Nothing under src/, tests/, README, or any v2 benchmark file was modified.
