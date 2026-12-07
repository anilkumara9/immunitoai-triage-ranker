"""Build DeepSP input CSVs from the Jain assay files and the therapeutics FASTA.

Jain: join assay files on (heavy, light) exactly as src/v2/benchmark.py
load_assays does; Name is a stable index (j137_001... / j24_001...) in HIC
file order. Therapeutics: parse examples/therapeutics.fasta (full-length
chains), Name is the antibody name, Heavy_Chain / Light_Chain are the full
chains; ANARCII numbers the variable domain and the inclusion lists drop
anything past IMGT 128, verified by comparing full-chain vs truncated
aligned strings in the run record.
"""
import csv
import sys

BASE = "/home/hatch/workspace/immunitoai-triage-ranker"
RAW = f"{BASE}/data/raw"


def jain(files, prefix, outp):
    merged = {}
    order = []
    for fname in files:
        with open(f"{RAW}/{fname}", newline="") as fh:
            for row in csv.DictReader(fh):
                key = (row["heavy"], row["light"])
                if key not in merged:
                    merged[key] = key
                    order.append(key)
    with open(outp, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Name", "Heavy_Chain", "Light_Chain"])
        for i, (h, l) in enumerate(order, 1):
            w.writerow([f"{prefix}_{i:03d}", h, l])
    print(f"{outp}: {len(order)} rows")


def therapeutics():
    seqs = {}
    name = None
    buf = []
    for line in open(f"{BASE}/examples/therapeutics.fasta"):
        line = line.strip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:], []
        elif line:
            buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    pairs = {}
    for k, v in seqs.items():
        base, chain = k.rsplit("_", 1)
        pairs.setdefault(base, {})[chain] = v
    with open(f"{BASE}/experiments/deepsp/work/input_therapeutics.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Name", "Heavy_Chain", "Light_Chain"])
        for base in sorted(pairs):
            w.writerow([base, pairs[base]["H"], pairs[base]["L"]])
    print(f"therapeutics: {len(pairs)} antibodies, chains: {sorted(seqs)}")


if __name__ == "__main__":
    jain(["jain2017biophyscial_HICRT.csv", "jain2017biophysical_ACSINS.csv",
          "jain2017biophysical_CSIBLI.csv", "jain2017biophysical_SAS.csv",
          "jain2017biophysical_SGACSINS.csv"], "j137",
         f"{BASE}/experiments/deepsp/work/input_jain137.csv")
    jain(["jain2024assessment_HIC.csv", "jain2024assessment_ACSINS.csv"], "j24",
         f"{BASE}/experiments/deepsp/work/input_jain2024.csv")
    therapeutics()
