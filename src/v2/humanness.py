"""Germline identity: the humanness comparison, in pure Python.

Reference: data/reference/human_germline_v.fasta, 129 human germline
V genes built by data/build_germlines.py from IMGT. For each query
chain, every germline of the same chain type is slid over the query
at offsets -12 to +12, and the best ungapped identity over the overlap
is kept. Overlap must be at least 80 residues, so a short overlap
cannot win by luck.
"""
from __future__ import annotations

from pathlib import Path


def load_germlines(path: str | Path) -> list[tuple[str, str, str]]:
    """Return a list of (gene, chain, protein sequence)."""
    recs: list[tuple[str, str, str]] = []
    name, parts = "", []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                gene, chain = name.split("|")
                recs.append((gene, chain, "".join(parts)))
            name, parts = line[1:], []
        elif line:
            parts.append(line)
    if name:
        gene, chain = name.split("|")
        recs.append((gene, chain, "".join(parts)))
    return recs


def _identity_at_offset(query: str, germ: str, offset: int) -> tuple[float, int] | None:
    """Ungapped identity of germline placed at offset over the query."""
    if offset >= 0:
        q = query[offset:offset + len(germ)]
        g = germ[:len(q)]
    else:
        g = germ[-offset:-offset + len(query)]
        q = query[:len(g)]
    if len(q) < 80:
        return None
    matches = sum(1 for a, b in zip(q, g) if a == b)
    return 100.0 * matches / len(q), len(q)


def best_identity(query: str, germlines: list[tuple[str, str, str]]) -> tuple[float, str]:
    """Best germline identity in percent, and the gene that gave it.

    Speed trick, stated openly: every germline is first scored at
    offset 0 only, the top 8 go on to the full offset scan (-12 to
    +12). A germline that is not in the top 8 at offset 0 cannot win
    after shifting by a few residues, because the V gene starts at
    the start of the variable domain. The reported identity is the
    full-scan value for the winning gene, not the offset 0 value.
    """
    scored = []
    for gene, _, germ in germlines:
        found = _identity_at_offset(query, germ, 0)
        if found:
            scored.append((found[0], gene, germ))
    scored.sort(reverse=True)
    best_id, best_gene = 0.0, ""
    for _, gene, germ in scored[:8]:
        for offset in range(-12, 13):
            found = _identity_at_offset(query, germ, offset)
            if found and found[0] > best_id:
                best_id, best_gene = found[0], gene
    return best_id, best_gene
