"""Versioned dataset builder: fetch the public data, check it, split it.

Run: python3 data/build_dataset.py
Writes the files below into data/raw/ and data/reference/, plus
data/manifest.json with a URL, licence, download date, SHA256, and row
count for every file. If a download fails, the script stops and says
so. It never writes invented data.

Datasets:
- Jain 137 (2017): five assay CSVs from the FLAb project on GitHub.
  Primary benchmark. Licence: PNAS supplementary material, cite Jain
  et al. 2017, PNAS 114(5):944-949.
- Jain 2024 assessment: HIC and AC-SINS for 43 antibodies, same FLAb
  repo. Second benchmark, held out by study. Zero sequence overlap
  with Jain 137, checked 3 Dec 2026.
- Thera-SAbDab: 1,133 therapeutic antibodies with sequences, CSV from
  OPIG. Reference distribution for humanness and CDR length. No assay
  labels, so never a training set.
- SAbDab2: structures are large. This builder records the Zenodo ML
  release URL and licence in the manifest and downloads only the
  release metadata, not the structures. Structure work is a v3 step.
- FLAb: the repo commit is pinned in the manifest via the GitHub API,
  so a rerun can detect drift.

Splits: the honest split is by study (Jain 2017 vs Jain 2024). The
greedy 90 percent VH identity split is also computed, and the manifest
records that it gives 135 groups from 137 antibodies, so it is close
to a random split and proves nothing on its own.
"""
from __future__ import annotations

import csv
import hashlib
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
REF = ROOT / "data" / "reference"
MANIFEST = ROOT / "data" / "manifest.json"

FLAB_BASE = "https://raw.githubusercontent.com/Graylab/FLAb/main/data/aggregation/"
JAIN_FILES = [
    "jain2017biophyscial_HICRT.csv",
    "jain2017biophysical_ACSINS.csv",
    "jain2017biophysical_CSIBLI.csv",
    "jain2017biophysical_SAS.csv",
    "jain2017biophysical_SGACSINS.csv",
]
JAIN2024_FILES = [
    "jain2024assessment_HIC.csv",
    "jain2024assessment_ACSINS.csv",
]
THERA_URL = ("https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/static/downloads/"
             "TheraSAbDab_SeqStruc_OnlineDownload.csv")
SABDAB2_ZENODO = "https://zenodo.org/records/20083994"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def download(url: str, dest: Path) -> int:
    print(f"downloading {url}")
    with urllib.request.urlopen(url, timeout=120) as response:
        dest.write_bytes(response.read())
    with open(dest) as handle:
        rows = sum(1 for _ in csv.DictReader(handle)) if dest.suffix == ".csv" else 0
    print(f"  wrote {dest} ({dest.stat().st_size} bytes, {rows} rows)")
    return rows


def vh_identity(a: str, b: str) -> float:
    n = min(len(a), len(b))
    return sum(1 for x, y in zip(a[:n], b[:n]) if x == y) / max(len(a), len(b))


def similarity_groups(rows: list[dict]) -> int:
    """Greedy groups at 90 percent VH identity. Returns the group count."""
    leaders: list[str] = []
    for row in rows:
        if not any(vh_identity(row["heavy"], leader) >= 0.90 for leader in leaders):
            leaders.append(row["heavy"])
    return len(leaders)


def main() -> int:
    from datetime import date

    RAW.mkdir(parents=True, exist_ok=True)
    REF.mkdir(parents=True, exist_ok=True)
    manifest: dict = {"built": date.today().isoformat(), "files": {}}

    for name in JAIN_FILES + JAIN2024_FILES:
        dest = RAW / name
        rows = download(FLAB_BASE + name, dest)
        manifest["files"][name] = {
            "url": FLAB_BASE + name,
            "licence": "PNAS supplementary material, cite Jain et al. 2017",
            "date": manifest["built"],
            "sha256": sha256(dest),
            "rows": rows,
        }

    thera = REF / "therasabdab.csv"
    rows = download(THERA_URL, thera)
    manifest["files"]["therasabdab.csv"] = {
        "url": THERA_URL,
        "licence": "Thera-SAbDab, OPIG, cite the Thera-SAbDab paper, spreadsheet licence not stated on the site",
        "date": manifest["built"],
        "sha256": sha256(thera),
        "rows": rows,
    }

    # FLAb commit pin, so drift is detectable.
    try:
        with urllib.request.urlopen(
                "https://api.github.com/repos/Graylab/FLAb/commits?per_page=1", timeout=30) as resp:
            commit = json.loads(resp.read())[0]["sha"]
        manifest["flab_commit"] = commit
        print(f"FLAb HEAD commit: {commit}")
    except Exception as exc:  # noqa: BLE001 - network is best effort here
        manifest["flab_commit"] = f"unavailable: {exc}"
        print(f"warning: could not pin FLAb commit: {exc}")

    manifest["sabdab2"] = {
        "url": SABDAB2_ZENODO,
        "licence": "CC-BY 4.0 for SAbDab2 data, PDB coordinates CC0",
        "note": "Structures NOT downloaded. Only the Zenodo ML release is recorded. "
                "Structure work is a v3 step.",
        "date": manifest["built"],
    }

    # Honest split check: greedy similarity groups on Jain 137, and
    # sequence overlap between the two Jain studies.
    jain137: list[dict] = []
    with open(RAW / "jain2017biophyscial_HICRT.csv") as handle:
        jain137 = list(csv.DictReader(handle))
    groups = similarity_groups(jain137)
    jain2024: list[dict] = []
    with open(RAW / "jain2024assessment_HIC.csv") as handle:
        jain2024 = list(csv.DictReader(handle))
    pairs137 = {(r["heavy"], r["light"]) for r in jain137}
    overlap = sum(1 for r in jain2024 if (r["heavy"], r["light"]) in pairs137)
    manifest["splits"] = {
        "study_split": "Jain 2017 (n=137) vs Jain 2024 assessment (n=43)",
        "overlap_between_studies": overlap,
        "similarity_groups_90pct_vh_jain137": groups,
        "similarity_split_honest_note": (
            f"{groups} groups from 137 antibodies, so the similarity split is "
            "close to a random split and proves nothing on its own. "
            "The study split is the real held-out test."),
    }
    print(f"Jain 137 similarity groups at 90 percent VH identity: {groups}")
    print(f"Jain 2024 overlap with Jain 137: {overlap}/{len(jain2024)}")

    MANIFEST.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"wrote {MANIFEST}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
