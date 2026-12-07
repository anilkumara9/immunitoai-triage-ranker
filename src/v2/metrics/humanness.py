"""Humanness: framework identity to the closest human germline V gene.

Real germline comparison, not a made up score. Reference set: 129
human germline V genes (55 IGHV, 41 IGKV, 33 IGLV), functional *01
alleles only, translated from the IMGT V-QUEST reference directory,
built by data/build_germlines.py, downloaded 3 Dec 2026.

Method: for each chain, slide the germline over the query at every
offset from -12 to +12, take the best ungapped identity over the
overlap, and report the best gene. The score is the mean of the VH
and VL identities. CDRs are included, which pulls every score down
a little, so this is a whole-V identity, not a framework-only one.
A high score means the sequence looks human. It does not prove low
immunogenicity: anti-drug antibodies and T cell epitopes are not
measured here.
"""
from __future__ import annotations

from src.v2.humanness import best_identity, load_germlines
from src.v2.metrics import MetricResult


def run(vh: str, vl: str, ctx: dict) -> MetricResult:
    germlines = ctx.get("germlines")
    if not germlines:
        return MetricResult(
            name="humanness",
            value=None,
            lower_is_better=False,
            reason="Humanness not computed: germline reference not loaded. "
                   "Run data/build_germlines.py and pass the file in.",
            details={},
        )
    vh_id, vh_gene = best_identity(vh, [g for g in germlines if g[1] == "IGHV"])
    vl_id, vl_gene = None, None
    if vl:
        # Try kappa and lambda pools separately and keep the better one,
        # so a lambda chain is not judged against kappa germlines.
        best_vl = (0.0, "")
        for chain in ("IGKV", "IGLV"):
            ident, gene = best_identity(vl, [g for g in germlines if g[1] == chain])
            if ident > best_vl[0]:
                best_vl = (ident, gene)
        vl_id, vl_gene = best_vl
    ids = [x for x in (vh_id, vl_id) if x is not None]
    mean_id = sum(ids) / len(ids) if ids else None
    if mean_id is None:
        return MetricResult(name="humanness", value=None, lower_is_better=False,
                            reason="Humanness could not be computed.", details={})
    return MetricResult(
        name="humanness",
        value=-mean_id,
        lower_is_better=True,
        reason=f"Closest human germline identity: VH {vh_id:.1f}% ({vh_gene})"
               + (f", VL {vl_id:.1f}% ({vl_gene})" if vl_id is not None else "")
               + f". Mean {mean_id:.1f}%. Higher is more human-like. This is whole-V "
               f"identity, CDRs included, and it is not an immunogenicity proof.",
        details={
            "vh_identity": round(vh_id, 1),
            "vh_germline": vh_gene,
            "vl_identity": round(vl_id, 1) if vl_id is not None else "",
            "vl_germline": vl_gene or "",
            "mean_identity": round(mean_id, 1),
        },
    )
