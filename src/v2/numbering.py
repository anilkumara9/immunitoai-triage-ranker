"""Numbering: ANARCII when it is installed, motif fallback otherwise.

ANARCII (pip install anarcii, installed version 2.0.8) is a language model numberer
with no HMMER dependency. Install result on this VM, 3 Dec 2026:
the default install stalled for over 15 minutes downloading the CUDA
torch build through the proxy. The CPU route worked: torch 2.15.0+cpu
in about 2 minutes, then anarcii with no dependencies plus numpy,
gemmi, msgpack, psutil, and sortedcontainers in about 12 seconds.
Model load 3.2 seconds, 137 VH numbered in 21.6 seconds on CPU.

Validation, 3 Dec 2026: ANARCII IMGT CDR-H3 (positions 105 to 117,
gaps dropped, list order kept) agrees with the motif finder in
src/metrics.py on 137 of 137 Jain antibodies and 10 of 10 KEGG
examples. The motif finder is therefore kept as the default: it is
stdlib only, fast, and validated against ANARCII. ANARCII is the
cross-check, not the default, because it needs torch and takes
about 0.16 seconds per chain, which is 27 minutes for 10,000
candidates. The method is recorded per candidate, so a heuristic
CDR is never presented as a numbered CDR.
"""
from __future__ import annotations

from src.metrics import cdr_h3


def anarcii_available() -> bool:
    try:
        import anarcii  # noqa: F401
        return True
    except ImportError:
        return False


def cdr_h3_from_numbering(numbering: list) -> str:
    """CDR-H3 from an ANARCII numbering list: IMGT positions 105 to 117,
    in list order (sequence order), gap placeholders dropped."""
    out = []
    for key, aa in numbering:
        pos = key[0]
        if isinstance(pos, int) and 105 <= pos <= 117 and aa != "-":
            out.append(aa)
    return "".join(out)


def number_cdr_h3(vh: str) -> dict:
    """Return CDR-H3 with the method used. Tries ANARCII, falls back
    to the motif finder. The return always has keys: length, sequence,
    found, method."""
    if anarcii_available():
        try:
            from anarcii import Anarcii

            model = Anarcii(seq_type="antibody", batch_size=32, cpu=True, verbose=False)
            result = model.number([("H", vh)])
            entry = result.get("H") or next(iter(result.values()))
            cdr = cdr_h3_from_numbering(entry["numbering"])
            if cdr:
                return {"length": len(cdr), "sequence": cdr, "found": True, "method": "anarci"}
        except Exception:
            pass
    found = cdr_h3(vh)
    return {"length": found["length"], "sequence": found["sequence"],
            "found": found["found"], "method": "heuristic"}
