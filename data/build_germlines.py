"""Build a human germline V gene protein set from IMGT nucleotide files.

Source: IMGT V-QUEST reference directory, Homo sapiens IG, files IGHV,
IGKV and IGLV (nucleotide V-REGION sequences). Downloaded 3 Dec 2026 from
https://www.imgt.org/download/V-QUEST/IMGT_V-QUEST_reference_directory/Homo_sapiens/IG/

Rules, all in the open:
- keep only functionality F (functional) entries
- keep only the *01 allele of each gene, so one sequence per gene
- strip IMGT gap dots, translate with the standard codon table
- drop any sequence with an internal stop codon or outside 85 to 135 aa

Output: data/reference/human_germline_v.fasta, one protein per gene.
Rerun any time to refresh from the same IMGT URLs.
"""
from __future__ import annotations

import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "data" / "reference"
BASE = "https://www.imgt.org/download/V-QUEST/IMGT_V-QUEST_reference_directory/Homo_sapiens/IG/"

CODON = {}
_bases = "TCAG"
_aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for _a in _bases:
    for _b in _bases:
        for _c in _bases:
            CODON[_a + _b + _c] = _aas[_i]
            _i += 1


def translate(dna: str) -> str:
    out = []
    for i in range(0, len(dna) - 2, 3):
        out.append(CODON.get(dna[i:i + 3], "X"))
    return "".join(out)


def read_fasta(text: str) -> list[tuple[str, str]]:
    recs: list[tuple[str, str]] = []
    name, parts = "", []
    for line in text.splitlines():
        if line.startswith(">"):
            if name:
                recs.append((name, "".join(parts)))
            name, parts = line[1:].strip(), []
        elif line.strip():
            parts.append(line.strip())
    if name:
        recs.append((name, "".join(parts)))
    return recs


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    kept: list[tuple[str, str, str]] = []
    for fname in ("IGHV", "IGKV", "IGLV"):
        url = BASE + fname + ".fasta"
        print(f"downloading {url}")
        with urllib.request.urlopen(url, timeout=120) as resp:
            text = resp.read().decode()
        recs = read_fasta(text)
        seen_genes: set[str] = set()
        n_func = n_allele = n_ok = 0
        for header, dna in recs:
            fields = header.split("|")
            if len(fields) < 3 or fields[3] != "F":
                continue
            n_func += 1
            gene = fields[1]
            if not gene.endswith("*01"):
                continue
            n_allele += 1
            base_gene = gene[:-3]
            if base_gene in seen_genes:
                continue
            seen_genes.add(base_gene)
            dna = dna.replace(".", "").upper()
            prot = translate(dna)
            if "*" in prot[:-1] or not (85 <= len(prot) <= 135):
                continue
            if prot.endswith("*"):
                prot = prot[:-1]
            kept.append((fname, base_gene, prot))
            n_ok += 1
        print(f"  {fname}: {len(recs)} records, {n_func} functional, "
              f"{n_allele} *01 alleles, {n_ok} kept")
    out = OUT_DIR / "human_germline_v.fasta"
    with open(out, "w") as handle:
        for chain, gene, prot in kept:
            handle.write(f">{gene}|{chain}\n{prot}\n")
    print(f"wrote {out}: {len(kept)} germline V genes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
