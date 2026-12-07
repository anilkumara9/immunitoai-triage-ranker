# Experiments v2: ANARCII, ESM-2, DeepSP, IgFold

Date: 3 December 2026. All attempts were run on this VM, CPU only,
no GPU, Python 3.12.3. What worked is recorded with times. What did
not run is recorded with the reason, not hidden.

## ANARCII: worked, and validated the motif finder

- Install: the default `pip install anarcii` stalled for over 15
  minutes downloading the CUDA torch build through the proxy, and
  was killed. The CPU route worked: torch 2.15.0+cpu in about 2
  minutes, then `pip install anarcii --no-deps` plus numpy, gemmi,
  msgpack, psutil, sortedcontainers in about 12 seconds. Installed
  version is anarcii 2.0.8, not 2.0.4 as RESEARCH.md said.
  Environment: /home/hatch/.venvs/v2cpu (experiment venv, not part
  of the deliverable; the ranker itself needs no torch).
- Run: model load 3.2 seconds. 10 KEGG VH numbered in 2.2 to 2.6
  seconds. 137 Jain VH numbered in 21.6 seconds on CPU, about
  0.16 seconds per chain.
- Result: ANARCII IMGT CDR-H3 (positions 105 to 117, gaps dropped,
  list order kept) agrees with the motif finder in src/metrics.py
  on 137 of 137 Jain antibodies and 10 of 10 KEGG examples.
- Decision: the motif finder stays the default. It is stdlib only,
  fast, and now validated against ANARCII. ANARCII is the
  cross-check, wired in src/v2/numbering.py, not the default,
  because it needs torch and would take about 27 minutes for
  10,000 candidates. The method is recorded per candidate.

## ESM-2 small: not run, blocked

- First attempt failed fast: the experiment venv had no scipy.
  scipy was installed after that.
- The rerun (esm2_t6_8M pseudo-log-likelihood on Jain 137 VH,
  batched masked passes, timed) was started and then stopped:
  the run needed user confirmation and the user declined it.
  It was not retried.
- What is known without running it: a PLL score needs one masked
  forward pass per residue, about 120 passes per chain, batched.
  No signal measurement exists, so ESM-2 is not shipped as a
  score in v2. The script is kept at /tmp/esm2_pll.py for a rerun
  if the user approves it later. Nothing about ESM-2 is claimed
  in the benchmark.

## DeepSP: not run, install not finished

- Repo cloned to /tmp/deepsp on 3 Dec 2026. LICENCE file verified
  in the repo: MIT, copyright 2024 Lailabcode. Models are Keras
  .h5 files, 17 MB total.
- The predictor needs TensorFlow/Keras 2.12, Biopython, and the
  ANARCI command line tool, which needs HMMER (not on this VM).
  The repo README says AbDev migrated to ANARCII, but
  deepsp_predictor.py still calls the ANARCI CLI, so running it
  here needs porting the alignment step to ANARCII first.
- The TensorFlow CPU install was started and then stopped with the
  ESM-2 run above. DeepSP was not run on any sequence. No DeepSP
  score is shipped in v2. The integration point is documented in
  src/v2/metrics/__init__.py: DeepSP would be one more metric
  module, returning SAP and SCM descriptors, once it runs.

## IgFold: not run, dependencies checked only

- PyPI metadata checked 3 Dec 2026: igfold 1.0.1 needs antiberty,
  biopython, einops, safetensors, and torch>=2.0. Licence is not
  stated on PyPI; the JHU Academic Software Licence (non-commercial)
  applies per RESEARCH.md, and must be checked before any
  commercial use.
- It was not installed and not run. No structure score is shipped
  in v2. The integration point is the same as DeepSP: one metric
  module for the shortlist only, with the predicted CDR-H3 error
  as a flag. Expected cost from the paper is under 25 seconds per
  antibody on GPU; CPU time was not measured here.

## What this means for v2

Only ANARCII produced a measured result, and it validated the
motif finder rather than replacing it. ESM-2, DeepSP, and IgFold
have no measured result in v2. None of them is shipped, none is
claimed, and the roadmap (FUTURE_ROADMAP.md, months 2 and 3)
gates each of them on a held-out measurement before it can enter
the ranker.
