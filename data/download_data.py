"""Download the public data used by this project. Run from the project root:
    python3 data/download_data.py

Jain 2017 data comes from the FLAb project on GitHub, which reformatted the
PNAS supplementary files. KEGG therapeutic sequences come from the KEGG REST
API. No login is needed for either source. If a download fails, the script
stops and says so. It never writes invented data.
"""
from __future__ import annotations

import csv
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
EXAMPLES = ROOT / "examples"

FLAB_BASE = "https://raw.githubusercontent.com/Graylab/FLAb/main/data/aggregation/"
JAIN_FILES = [
    "jain2017biophyscial_HICRT.csv",
    "jain2017biophysical_ACSINS.csv",
    "jain2017biophysical_CSIBLI.csv",
    "jain2017biophysical_SAS.csv",
    "jain2017biophysical_SGACSINS.csv",
]

KEGG_DRUGS = [
    ("trastuzumab", "D03257", "HER2"),
    ("pembrolizumab", "D10574", "PD-1"),
    ("nivolumab", "D10316", "PD-1"),
    ("adalimumab", "D02597", "TNF"),
    ("cetuximab", "D03455", "EGFR"),
    ("ipilimumab", "D04603", "CTLA-4"),
    ("atezolizumab", "D10773", "PD-L1"),
    ("durvalumab", "D10808", "PD-L1"),
    ("avelumab", "D10817", "PD-L1"),
    ("cemiplimab", "D11108", "PD-1"),
]


def download(url: str, dest: Path) -> None:
    print(f"downloading {url}")
    with urllib.request.urlopen(url, timeout=60) as response:
        dest.write_bytes(response.read())
    print(f"wrote {dest} ({dest.stat().st_size} bytes)")


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    for name in JAIN_FILES:
        dest = RAW / name
        download(FLAB_BASE + name, dest)
        with open(dest) as handle:
            rows = list(csv.DictReader(handle))
        print(f"  {name}: {len(rows)} rows")
        if len(rows) != 137:
            print(f"  WARNING: expected 137 rows, got {len(rows)}")

    # KEGG: parse the SEQUENCE section of each drug entry.
    import re

    fasta_lines: list[str] = []
    for name, code, target in KEGG_DRUGS:
        txt = urllib.request.urlopen(f"https://rest.kegg.jp/get/{code}", timeout=60).read().decode()
        lines = txt.splitlines()
        seq_lines: list[str] = []
        in_seq = False
        for line in lines:
            if line.startswith("SEQUENCE"):
                in_seq = True
                seq_lines.append(line[12:])
                continue
            if in_seq:
                if line.startswith("            "):
                    seq_lines.append(line)
                else:
                    break
        text = "\n".join(seq_lines)
        parts = re.split(r"\(Light chain\)", text)
        if len(parts) < 2:
            print(f"  WARNING: no light chain found for {name} ({code}), skipped")
            continue
        heavy = re.sub(r"[^A-Z]", "", parts[0].replace("(Heavy chain)", ""))
        light = re.sub(r"[^A-Z]", "", parts[1].split("(Disulfide")[0])
        print(f"  {name} ({code}, {target}): heavy {len(heavy)}, light {len(light)}")
        fasta_lines += [f">{name}_H", heavy, f">{name}_L", light]
    (EXAMPLES / "therapeutics.fasta").write_text("\n".join(fasta_lines) + "\n")
    print("wrote examples/therapeutics.fasta")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
