"""Sequence metrics for antibody triage. Stdlib only, every formula in the open.

No binding prediction here. These metrics describe whether a sequence
looks like a drug that can be made, stored and dosed, not whether it binds.

Fixes in v2, see AUDIT.md flaws 5 to 8:
- variable_domain is cut at the framework 4 end motif, not at a fixed
  120/107. The fixed cut is kept only as a labelled fallback.
- cdr_h3 returns the earliest end motif and knows YFC starts and
  WGAG/WGPG/WDQG ends.
- liabilities never counts one asparagine twice, and methionine is
  counted, not just noticed in CDR-H3.
- charge is computed per chain, so an Fv has two N termini and two
  C termini. Cysteine is left out of charge: the conserved cysteines
  are disulfide bonded and carry no free thiol charge.
- aggregation windows are scored per chain. No window spans the
  VH/VL junction, because that peptide does not exist in the protein.
"""
from __future__ import annotations

import re

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

# Kyte-Doolittle hydrophobicity, one number per amino acid.
KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# pKa values used for charge and pI. Same set Biopython ProtParam uses,
# except cysteine, which is left out (see module docstring).
PKA = {
    "Nterm": 8.0, "Cterm": 3.1, "D": 3.9, "E": 4.3, "H": 6.0,
    "Y": 10.1, "K": 10.5, "R": 12.5,
}

# Framework 4 end motifs. Heavy: WGQGTLVTVSS and its variants.
# Light kappa: FGQGTKVEIK and variants, including chimeric mouse
# frameworks such as cetuximab FGAGTKLELK and cemiplimab FGPGTVVDFR.
# The kappa regex is loose on purpose, so it is only searched in the
# framework 4 window, residues 80 to 130 of a full length chain.
# Light lambda: FGTGTKVTVL and variants.
VH_FR4 = re.compile(r"WG[QK]G[T][A-Z]{0,4}TV[ST][SA]?")
VL_FR4_KAPPA = re.compile(r"FG[QGAP]GT[KV][A-Z]{0,4}[A-Z][KR](?![TV])")
VL_FR4_LAMBDA = re.compile(r"FGTGTKVTVL|FG[QG]GT[KR][VL]?TVL|FGGGTKLTVL|FGQGTRLTVL")


def clean(seq: str) -> str:
    """Upper-case a sequence and reject anything that is not a standard amino acid."""
    s = seq.strip().upper().replace(" ", "").replace("\t", "").replace("\n", "")
    bad = sorted(set(s) - VALID_AA)
    if bad:
        first = next(i for i, a in enumerate(s) if a in set(bad))
        raise ValueError(f"invalid amino acid(s): {','.join(bad)} (first at position {first + 1})")
    if not s:
        raise ValueError("empty sequence")
    return s


def variable_domain(seq: str, chain: str) -> tuple[str, str]:
    """Return (variable domain, method) for a chain.

    Method is one of:
    - "as-is": chain is 150 residues or shorter, already a variable domain.
    - "fr4-motif": cut at the end of the framework 4 motif.
    - "fixed-fallback": no motif found, fell back to 120 (H) or 107 (L).
      This is the old v1 cut. Treat any score from it as approximate.
    """
    s = clean(seq)
    if len(s) <= 150:
        return s, "as-is"
    if chain == "H":
        match = VH_FR4.search(s, 80)
        if match:
            return s[:match.end()], "fr4-motif"
    else:
        window = s[80:130]
        match = VL_FR4_KAPPA.search(window) or VL_FR4_LAMBDA.search(window)
        if match:
            return s[:80 + match.end()], "fr4-motif"
    return (s[:120] if chain == "H" else s[:107]), "fixed-fallback"


def _charge_from_counts(counts: dict[str, int], ph: float, n_termini: int = 1) -> float:
    charge = n_termini * 1.0 / (1.0 + 10.0 ** (ph - PKA["Nterm"]))
    charge -= n_termini * 1.0 / (1.0 + 10.0 ** (PKA["Cterm"] - ph))
    for aa, pka in (("D", PKA["D"]), ("E", PKA["E"]), ("H", PKA["H"]),
                    ("Y", PKA["Y"]), ("K", PKA["K"]), ("R", PKA["R"])):
        n = counts.get(aa, 0)
        if not n:
            continue
        if aa in ("D", "E", "Y"):
            charge -= n / (1.0 + 10.0 ** (pka - ph))
        else:
            charge += n / (1.0 + 10.0 ** (ph - pka))
    return charge


def net_charge(seq: str, ph: float = 7.4) -> float:
    """Net charge of one chain at a pH, from Henderson-Hasselbalch."""
    s = clean(seq)
    counts = {aa: s.count(aa) for aa in "DEHYKR"}
    return _charge_from_counts(counts, ph)


def fv_charge(vh: str, vl: str, ph: float = 7.4) -> float:
    """Net charge of an Fv: sum of the two chains, each with its own termini."""
    total = 0.0
    for chain in (vh, vl):
        if not chain:
            continue
        s = clean(chain)
        counts = {aa: s.count(aa) for aa in "DEHYKR"}
        total += _charge_from_counts(counts, ph)
    return total


def isoelectric_point(seq: str) -> float:
    """pI by bisection: the pH where net charge crosses zero."""
    s = clean(seq)
    counts = {aa: s.count(aa) for aa in "DEHYKR"}
    lo, hi = 0.0, 14.0
    for _ in range(40):
        mid = (lo + hi) / 2.0
        if _charge_from_counts(counts, mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def fv_isoelectric_point(vh: str, vl: str) -> float:
    """pI of an Fv, from the summed per-chain charge function."""
    counts_list = []
    for chain in (vh, vl):
        if not chain:
            continue
        s = clean(chain)
        counts_list.append({aa: s.count(aa) for aa in "DEHYKR"})

    def total(ph: float) -> float:
        return sum(_charge_from_counts(c, ph) for c in counts_list)

    lo, hi = 0.0, 14.0
    for _ in range(40):
        mid = (lo + hi) / 2.0
        if total(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def mean_hydrophobicity(seq: str) -> float:
    s = clean(seq)
    return sum(KD[a] for a in s) / len(s)


def window_scores(seq: str, size: int = 5) -> list[float]:
    """Mean Kyte-Doolittle score for every sliding window of `size`."""
    s = clean(seq)
    if len(s) < size:
        return [mean_hydrophobicity(s)]
    return [sum(KD[a] for a in s[i:i + size]) / size for i in range(len(s) - size + 1)]


def aggregation_windows(seq: str, size: int = 5, cutoff: float = 2.0) -> dict:
    """Count hydrophobic windows in ONE chain. A window above the cutoff is a hotspot.

    Cutoff 2.0 on a 5-residue Kyte-Doolittle mean is a simple,
    published-style rule, not Aggrescan3D, which needs a 3D structure
    and is not used here. Call this per chain, never on VH plus VL
    joined, because a window spanning the junction is not a real peptide.
    """
    w = window_scores(seq, size)
    hot = [(i + 1, round(x, 2)) for i, x in enumerate(w) if x > cutoff]
    return {
        "max_window": round(max(w), 2),
        "hot_windows": len(hot),
        "hot_values": [v for _, v in hot],
        "hot_positions": [p for p, _ in hot],
    }


# CDR-H3 start motifs: (motif, residues to skip to reach past the conserved Cys).
# YYC is the common case. YFC and YFCA cover Jain misses. LCG and FYC cover
# the last two Jain misses, where the cysteine is preceded by L or F, not Y.
CDR_H3_STARTS = (("YFCA", 3), ("YYC", 3), ("YFC", 3), ("LCG", 2), ("FYC", 3))
# CDR-H3 end motifs: the conserved tryptophan that starts framework 4.
CDR_H3_ENDS = ("WGQG", "WGRG", "WGKG", "WGAG", "WGPG", "WDQG")


def cdr_h3(vh: str) -> dict:
    """Extract CDR-H3 between the conserved Cys motif and the Trp motif.

    Start is the latest start motif in the sequence, because the CDR-H3
    cysteine is the last such cysteine before framework 4. End is the
    earliest end motif after the start, because the first Trp motif
    after the start opens framework 4. Returns length and sequence,
    or length None when the motifs are not found.
    """
    s = clean(vh)
    start, start_len = -1, 0
    for motif, skip in CDR_H3_STARTS:
        pos = s.rfind(motif)
        if pos > start:
            start, start_len = pos, skip
    if start < 0:
        return {"length": None, "sequence": None, "found": False}
    end = -1
    for motif in CDR_H3_ENDS:
        pos = s.find(motif, start + start_len)
        if pos > start and (end < 0 or pos < end):
            end = pos
    if end < 0:
        return {"length": None, "sequence": None, "found": False}
    cdr = s[start + start_len:end]
    return {"length": len(cdr), "sequence": cdr, "found": True}


# motif, what it means, risk
LIABILITY_MOTIFS = [
    ("NG", "deamidation"),
    ("NS", "deamidation"),
    ("DG", "isomerisation"),
    ("DS", "isomerisation"),
    ("DP", "acid cleavage"),
]


def liabilities(seq: str, chain: str) -> list[dict]:
    """Find chemical liability motifs, with 1-based positions in the input sequence.

    One asparagine is counted once. If it is both an NG or NS motif and
    an N-glycosylation sequon, the two are merged into one entry, so the
    same residue is never counted twice.
    """
    s = clean(seq)
    out: list[dict] = []
    for motif, kind in LIABILITY_MOTIFS:
        start = 0
        while True:
            i = s.find(motif, start)
            if i < 0:
                break
            out.append({"chain": chain, "position": i + 1, "motif": motif, "type": kind})
            start = i + 1
    for i, aa in enumerate(s):
        if aa == "M":
            out.append({"chain": chain, "position": i + 1, "motif": "M", "type": "oxidation"})
        if aa == "N" and i + 2 < len(s) and s[i + 1] != "P" and s[i + 2] in ("S", "T"):
            seq_motif = s[i:i + 3]
            merged = False
            for entry in out:
                if entry["position"] == i + 1 and entry["motif"] in ("NG", "NS"):
                    entry["motif"] = seq_motif
                    entry["type"] = entry["type"] + "+N-glycosylation"
                    merged = True
                    break
            if not merged:
                out.append({"chain": chain, "position": i + 1, "motif": seq_motif,
                            "type": "N-glycosylation"})
    out.sort(key=lambda d: (d["chain"], d["position"]))
    return out
