"""Target module: public competitor and clinical data for CD40, GITR, CXCR4.

This module does not design binders and does not predict binding. It
answers one question for a triage meeting: what already exists against
this target, so a new candidate can be judged against a real bar.

Data lives in data/targets.csv, checked 3 Dec 2026 from the sources
named in each row. Status is a snapshot, not live data: check
ClinicalTrials.gov before quoting a phase in a meeting. Add a target
by adding rows to the CSV, not by editing this code.
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
TARGETS_CSV = ROOT / "data" / "targets.csv"

TARGETS = ("CD40", "GITR", "CXCR4")


def load_competitors(target: str | None = None) -> list[dict]:
    """All competitor rows, or only one target. Target names are CD40, GITR, CXCR4."""
    with open(TARGETS_CSV, newline="") as handle:
        rows = list(csv.DictReader(handle))
    if target:
        rows = [r for r in rows if r["target"] == target]
    return rows


def target_summary(target: str) -> dict:
    """One target in plain words: what exists, what is approved, what failed."""
    rows = load_competitors(target)
    if not rows:
        raise ValueError(f"unknown target {target!r}, known targets: {', '.join(TARGETS)}")
    approved = [r for r in rows if "approved" in r["status"].lower()]
    antibodies = [r for r in rows if r["modality"] == "antibody"]
    return {
        "target": target,
        "competitors": len(rows),
        "approved": [r["competitor"] for r in approved],
        "antibody_competitors": [r["competitor"] for r in antibodies],
        "rows": rows,
    }


def bar_for_new_candidate(target: str) -> str:
    """The bar a new antibody against this target must clear, in plain words."""
    if target == "CD40":
        return ("No CD40 agonist antibody is approved. The bar is tolerability: "
                "selicrelumab hit dose limiting cytokine release at 0.25 mg/kg, "
                "mitazalimab hit liver toxicity, sotigalimab hit infusion reactions. "
                "A new CD40 agonist must beat that safety bar, not just bind.")
    if target == "GITR":
        return ("No GITR agonist is approved. Every bivalent agonist antibody so far "
                "showed limited single-agent activity, including TRX518 and BMS-986156. "
                "A new GITR candidate needs a reason it will work where those did not, "
                "such as a different format or a combination plan.")
    if target == "CXCR4":
        return ("Three CXCR4 antagonists are approved, but all are small molecules or "
                "peptides for stem cell mobilization or WHIM syndrome. The only antibody "
                "competitor is ulocuplumab, still in Phase I/II. An antibody must show "
                "why it beats a cheap small molecule for the same target.")
    raise ValueError(f"unknown target {target!r}")
