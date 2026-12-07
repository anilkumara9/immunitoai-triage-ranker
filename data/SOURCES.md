# Data sources

All data in this project is public. Nothing here is ImmunitoAI private data.
No candidate names, sequences or assay results from ImmunitoAI were used,
because none were shared. Every file below is fetched by
data/build_dataset.py or data/build_germlines.py, and recorded in
data/manifest.json with a URL, a licence, a download date, a SHA256,
and a row count. If a source is down, the builder stops and says so.

## Benchmark: Jain et al. 2017, 137 clinical antibodies

Source paper: Jain, T. et al. (2017) Biophysical properties of the
clinical-stage antibody landscape. PNAS 114(5):944-949.
DOI: 10.1073/pnas.1616408114

Files in `data/raw/` are the reformatted CSVs from the FLAb project
(Graylab, GitHub), which republished the PNAS supplementary files:
https://github.com/Graylab/FLAb/tree/main/data/aggregation

- `jain2017biophyscial_HICRT.csv` (note the upstream spelling "biophyscial")
- `jain2017biophysical_ACSINS.csv`
- `jain2017biophysical_CSIBLI.csv`
- `jain2017biophysical_SAS.csv`
- `jain2017biophysical_SGACSINS.csv`

Each file has 137 rows: heavy chain variable sequence, light chain
variable sequence, and one measured assay value. The five files were
merged on the exact heavy plus light sequence pair. No antibody names
are in the FLAb files, so benchmark rows are labelled jain-001 to
jain-137 in file order. Licence: PNAS supplementary material, cited
above. Reuse the files with that citation. FLAb HEAD commit pinned
in data/manifest.json on 3 Dec 2026: e05e3f0135783ffb7de412df6a1467e7a0031911.

## Second benchmark: Jain 2024 assessment, 43 antibodies

Files in `data/raw/` from the same FLAb repo:

- `jain2024assessment_HIC.csv` (43 rows)
- `jain2024assessment_ACSINS.csv` (43 rows)

Same assays as Jain 2017, different antibodies, zero sequence overlap
with Jain 137, checked 3 Dec 2026. Held out by study, not by random
split. Licence: same as Jain 2017 above. Good is defined the same way
(HIC under 10 minutes and AC-SINS under 5 nm): 10 good out of 43.

## Reference distribution: Thera-SAbDab, 1,133 therapeutics

File: `data/reference/therasabdab.csv`, downloaded 3 Dec 2026 from
https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/static/downloads/TheraSAbDab_SeqStruc_OnlineDownload.csv

1,133 rows, every row with a heavy and a light sequence. Used as the
reference distribution for humanness and CDR length, and as the
sample for the humanness check in the benchmark (first 150 rows).
No assay labels, so never a training set. Licence: the Thera-SAbDab
paper is CC BY. The spreadsheet licence was not stated on the site.
Cite Thera-SAbDab (OPIG) when reusing it.

## Humanness reference: IMGT human germline V genes, 129 genes

File: `data/reference/human_germline_v.fasta`, built 3 Dec 2026 by
data/build_germlines.py from the IMGT V-QUEST reference directory,
Homo sapiens IG:
https://www.imgt.org/download/V-QUEST/IMGT_V-QUEST_reference_directory/Homo_sapiens/IG/

Files IGHV, IGKV, IGLV, nucleotide V-REGION sequences. Rules: keep
functionality F only, keep the *01 allele of each gene, strip IMGT
gap dots, translate with the standard codon table, drop any sequence
with an internal stop codon or outside 85 to 135 amino acids. Result:
55 IGHV, 41 IGKV, 33 IGLV, 129 genes. Licence: IMGT data is free for
academic use; check the IMGT licence page before commercial reuse.

## Examples: 10 approved therapeutic antibodies

Sequences from KEGG Drug, via the KEGG REST API
(https://rest.kegg.jp/get/Dxxxxx), fetched 3 December 2026.
KEGG Drug is a public database. Each entry lists the full heavy and
light chain amino acid sequence.

| antibody | KEGG | target |
|---|---|---|
| trastuzumab | D03257 | HER2 |
| pembrolizumab | D10574 | PD-1 |
| nivolumab | D10316 | PD-1 |
| adalimumab | D02597 | TNF |
| cetuximab | D03455 | EGFR |
| ipilimumab | D04603 | CTLA-4 |
| atezolizumab | D10773 | PD-L1 |
| durvalumab | D10808 | PD-L1 |
| avelumab | D10817 | PD-L1 |
| cemiplimab | D11108 | PD-1 |

Note: KEGG REST returns no SEQUENCE section for some drugs, including
rituximab, bevacizumab, infliximab and omalizumab. Those were left out
rather than copied from an unverified source.

## Target data: CD40, GITR, CXCR4 competitors

File: `data/targets.csv`, checked 3 Dec 2026 from the sources named
in each row (PMC reviews and a CXCR4 review). 15 rows: 5 per target.
Status is a snapshot, not live data. Check ClinicalTrials.gov before
quoting a phase in a meeting.

## What was NOT obtained

- The full Thera-SAbDab bulk download was not used in v1. In v2 the
  CSV was obtained (see above). The spreadsheet is the current list,
  not a pinned PL number. Record the download date when reusing it.
- SAbDab2 structures were not downloaded. The Zenodo ML release is
  recorded in data/manifest.json (record 20083994, CC-BY 4.0). The
  structures are large and v2 is sequence only. Structure work is a
  v3 step.
- Full OAS (Observed Antibody Space) was not downloaded. It is over
  700 GB. A small filtered subset is a v3 step if humanness needs a
  repertoire reference beyond germlines.
- PROPHET-Ab / GDPa1 was not downloaded. Access is gated and needs
  contact information shared with the host. It is a possible second
  benchmark for v3, after reading the gated terms.
- DOTAD was not used. Its labels mix experimental and predicted
  values, so it is lookup only, never training data.
- No SAbDab2 structures, no FLAb training set, no private data.

## Reproduce the downloads

Run `python3 data/build_dataset.py` from the project root. It fetches
the Jain 137 and Jain 2024 CSVs and the Thera-SAbDab CSV, pins the
FLAb commit, and writes data/manifest.json. Run
`python3 data/build_germlines.py` to rebuild the germline set from
IMGT. If a source is down, the builder stops and says so.
