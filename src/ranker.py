"""Rank antibody candidates by developability, sequence only.

Version 2. The main output is the Pareto front and the per-axis
scores, computed in src/v2. This module keeps the v1 scoring functions
working, with the audit fixes applied:

- No percentile claim. Thresholds are the real Jain 137 percentiles
  computed on 3 Dec 2026 by scripts/compute_reference.py and stored
  in src/v2/reference.py. Hot windows p5 0, p95 8. Mean Kyte-Doolittle
  p5 -0.457, p95 -0.198. Fv charge p5 -3.29, p95 5.65. Fv pI p5 5.25,
  p95 9.56. CDR-H3 length p5 8, p95 18. Motif liabilities p5 0, p95 6.
- Weights are fixed and shown here, not fitted to any benchmark.
  Aggregation 30, solubility 25, liabilities 20, charge 15, CDR-H3 10.
  They are arbitrary. The sensitivity check in results/benchmark_v2.md
  shows equal weights give almost the same ranking. The total score is
  a secondary sort only. It never decides a verdict on its own.
- Charge is counted once. The solubility score no longer penalises
  charge, and Fv charge is the sum of two per-chain charges, so the
  Fv has two N termini and two C termini.
- A missed CDR-H3 is missing, not 50. If it is missing, the total is
  the weighted mean of the other four subscores, rescaled.
- Methionine is scored by count, not just by presence in CDR-H3.
- One asparagine is never counted twice as a liability.
- Verdicts are flag based only: pass means no hard flag, warn means
  one hard flag, reject means two or more. The total score does not
  override the flags and the flags do not override a missing CDR.

This does NOT predict binding. A high score means the molecule looks
makeable if it binds. A low score means do not spend synthesis money first.
"""
from __future__ import annotations

from src.metrics import (
    aggregation_windows,
    cdr_h3,
    clean,
    fv_charge,
    fv_isoelectric_point,
    liabilities,
    mean_hydrophobicity,
    net_charge,
    variable_domain,
)

VERSION = "2.0.0"
WEIGHTS = {"aggregation": 30, "solubility": 25, "liabilities": 20, "charge": 15, "cdr": 10}

# Hard flag cuts: real Jain 137 percentiles, computed 3 Dec 2026.
# See src/v2/reference.py for the provenance and the recompute command.
FLAG_HOT_WINDOWS = 8
FLAG_MEAN_KD = -0.198
FLAG_MOTIF = 6
FLAG_CHARGE_LOW = -3.29
FLAG_CHARGE_HIGH = 5.65
FLAG_PI_LOW = 5.25
FLAG_PI_HIGH = 9.56
FLAG_CDR_LEN_LOW = 8
FLAG_CDR_LEN_HIGH = 18


def _band(value: float, cuts: list[tuple[float, int]]) -> int:
    """Step score: first cut the value is under wins. Cuts are (limit, score)."""
    for limit, score in cuts:
        if value <= limit:
            return score
    return cuts[-1][1]


def agg_score(hot: int, max_window: float) -> int:
    score = _band(hot, [(2, 100), (5, 75), (8, 50), (10**9, 25)])
    if max_window >= 3.5:
        score -= 15
    return max(0, score)


def solubility_score(mean_kd: float) -> int:
    """Solubility proxy from mean hydrophobicity only. No charge penalty:
    charge is scored once, in the charge subscore."""
    return _band(mean_kd, [(-0.40, 100), (-0.30, 85), (-0.20, 65), (10**9, 40)])


def liability_score(motif_count: int, met_count: int, m_in_cdr_h3: bool) -> int:
    """Motif band, minus 2 per methionine above 2 (capped at 10),
    minus 5 if any methionine sits in CDR-H3."""
    score = _band(motif_count, [(1, 100), (3, 80), (5, 60), (10**9, 35)])
    score -= min(10, 2 * max(0, met_count - 2))
    if m_in_cdr_h3:
        score -= 5
    return max(0, score)


def charge_score(charge: float, pi: float) -> int:
    score = _band(abs(charge), [(3, 100), (5, 80), (7, 55), (10**9, 30)])
    if pi < 6.0 or pi > 9.0:
        score -= 10
    return max(0, score)


def cdr_score(length: int | None) -> int | None:
    """CDR-H3 length score. None means not found: missing, not a middle score."""
    if length is None:
        return None
    if 8 <= length <= 16:
        return 100
    if 5 <= length <= 20:
        return 70
    return 40


def total_from_subscores(sub: dict) -> int:
    """Weighted mean of the subscores that exist. If CDR-H3 is missing,
    the other four weights are rescaled to 100."""
    present = {k: v for k, v in sub.items() if v is not None}
    weight_sum = sum(WEIGHTS[k] for k in present)
    return round(sum(present[k] * WEIGHTS[k] for k in present) / weight_sum)


def score_candidate(name: str, heavy: str, light: str) -> dict:
    """Score one paired heavy and light chain. Light may be empty."""
    vh, vh_method = variable_domain(heavy, "H")
    vl, vl_method = variable_domain(light, "L") if light else ("", "as-is")
    liab_h = liabilities(vh, "H")
    liab_l = liabilities(vl, "L") if vl else []
    all_liab = liab_h + liab_l
    motif = [x for x in all_liab if x["type"] != "oxidation"]
    met_entries = [x for x in all_liab if x["type"] == "oxidation"]
    h3 = cdr_h3(vh)
    agg_h = aggregation_windows(vh) if vh else {"hot_windows": 0, "max_window": 0.0, "hot_positions": []}
    agg_l = aggregation_windows(vl) if vl else {"hot_windows": 0, "max_window": 0.0, "hot_positions": []}
    hot_total = agg_h["hot_windows"] + agg_l["hot_windows"]
    max_window = max(agg_h["max_window"], agg_l["max_window"])
    charge = fv_charge(vh, vl)
    vh_charge = net_charge(vh) if vh else 0.0
    vl_charge = net_charge(vl) if vl else 0.0
    pi = fv_isoelectric_point(vh, vl)
    kd = mean_hydrophobicity(vh + vl)
    m_in_cdr = bool(h3["sequence"] and "M" in h3["sequence"])

    sub = {
        "aggregation": agg_score(hot_total, max_window),
        "solubility": solubility_score(kd),
        "liabilities": liability_score(len(motif), len(met_entries), m_in_cdr),
        "charge": charge_score(charge, pi),
        "cdr": cdr_score(h3["length"]),
    }
    total = total_from_subscores(sub)

    flags: list[str] = []
    if hot_total > FLAG_HOT_WINDOWS:
        flags.append("many aggregation hotspots")
    if max_window >= 3.5:
        flags.append("very hydrophobic window")
    if kd > FLAG_MEAN_KD:
        flags.append("high mean hydrophobicity")
    if len(motif) > FLAG_MOTIF:
        flags.append("many chemical liabilities")
    if charge < FLAG_CHARGE_LOW or charge > FLAG_CHARGE_HIGH:
        flags.append("net charge outside clinical range")
    if pi < FLAG_PI_LOW or pi > FLAG_PI_HIGH:
        flags.append("pI outside clinical range")
    if h3["length"] is not None and (h3["length"] > FLAG_CDR_LEN_HIGH or h3["length"] < FLAG_CDR_LEN_LOW):
        flags.append("CDR-H3 length outlier")
    if m_in_cdr:
        flags.append("methionine in CDR-H3")

    if not flags:
        verdict = "pass"
    elif len(flags) == 1:
        verdict = "warn"
    else:
        verdict = "reject"

    worst = min((k for k, v in sub.items() if v is not None), key=lambda k: sub[k])
    reason = (
        f"{verdict.upper()}: total {total} (secondary only), "
        f"worst axis {worst} {sub[worst]}, "
        f"{hot_total} hot windows, {len(motif)} motif liabilities, {len(met_entries)} Met, "
        f"CDR-H3 {h3['length'] if h3['length'] is not None else 'not found'}, "
        f"Fv charge {charge:.1f} (VH {vh_charge:.1f}, VL {vl_charge:.1f}). "
        f"Flags: {'; '.join(flags) if flags else 'none'}."
    )
    positions = "; ".join(f"{x['chain']}{x['position']}:{x['motif']}" for x in all_liab)
    return {
        "name": name,
        "version": VERSION,
        "vh_len": len(vh),
        "vl_len": len(vl),
        "vh_method": vh_method,
        "vl_method": vl_method,
        "vh_charge": round(vh_charge, 2),
        "vl_charge": round(vl_charge, 2),
        "fv_charge": round(charge, 2),
        "fv_pi": round(pi, 2),
        "fv_mean_kd": round(kd, 3),
        "agg_max_window": max_window,
        "agg_hot_windows": hot_total,
        "agg_hot_windows_vh": agg_h["hot_windows"],
        "agg_hot_windows_vl": agg_l["hot_windows"],
        "agg_hot_positions": "; ".join(
            [f"H{p}" for p in agg_h["hot_positions"]] + [f"L{p}" for p in agg_l["hot_positions"]]),
        "cdr_h3_len": h3["length"] if h3["length"] is not None else "",
        "cdr_h3_seq": h3["sequence"] or "",
        "cdr_h3_found": h3["found"],
        "liabilities_motif": len(motif),
        "liabilities_m_count": len(met_entries),
        "liabilities_total": len(all_liab),
        "liability_positions": positions,
        "agg_score": sub["aggregation"],
        "solubility_score": sub["solubility"],
        "liability_score": sub["liabilities"],
        "charge_score": sub["charge"],
        "cdr_score": sub["cdr"] if sub["cdr"] is not None else "",
        "total_score": total,
        "verdict": verdict,
        "flags": "; ".join(flags),
        "reason": reason,
    }


def read_fasta(path: str) -> list[tuple[str, str, str]]:
    """Read a FASTA file and pair heavy and light chains by base name.

    Headers must end in _H, _L, |H or |L, for example >trastuzumab_H.
    Returns a list of (base name, heavy sequence, light sequence).
    A missing light chain is returned as an empty string.
    A duplicate header is an error: the file is ambiguous, and silently
    keeping the last copy would hide a mistake.
    """
    records: dict[str, str] = {}
    order: list[str] = []
    name = ""
    seq_parts: list[str] = []

    def flush() -> None:
        if name:
            if name in records:
                raise ValueError(f"duplicate FASTA header: {name!r}")
            records[name] = "".join(seq_parts)

    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                name = line[1:].strip().split()[0]
                seq_parts = []
                order.append(name)
            else:
                seq_parts.append(line)
    flush()

    paired: dict[str, dict[str, str]] = {}
    for header in order:
        if header.endswith(("_H", "|H")):
            base, chain = header[:-2], "H"
        elif header.endswith(("_L", "|L")):
            base, chain = header[:-2], "L"
        else:
            raise ValueError(f"header {header!r} must end in _H or _L")
        # No sequence validation here: a bad sequence is caught when that
        # candidate is scored, so one bad candidate cannot abort the run.
        paired.setdefault(base, {})[chain] = records[header]
    return [(base, chains.get("H", ""), chains.get("L", "")) for base, chains in paired.items()]
