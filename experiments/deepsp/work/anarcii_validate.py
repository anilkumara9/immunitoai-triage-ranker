"""Validate ANARCII port vs repo ANARCI aligned CSVs, position by position.
Ground truth: experiments/deepsp/repo/seq_aligned_H2_imgt.csv and
seq_aligned_KL2_imgt.csv (ANARCI IMGT output for the 16 mAbs in
seq_H.fasta / seq_L.fasta). Builds DeepSP aligned strings (145 H + 127 L)
from both sources using DeepSP's own inclusion lists and dicts, then compares.
Stdlib only + anarcii. Run with the v2cpu venv."""
import csv, time, sys

REPO = "/home/hatch/workspace/immunitoai-triage-ranker/experiments/deepsp/repo"

H_INC = [str(i) for i in range(1, 111)] + ["111","111A","111B","111C","111D","111E","111F","111G","111H",
    "112I","112H","112G","112F","112E","112D","112C","112B","112A","112"] + [str(i) for i in range(113,129)]
L_INC = [str(i) for i in range(1, 128)]
H_DICT = {p:i for i,p in enumerate(H_INC)}
L_DICT = {p:i for i,p in enumerate(L_INC)}
assert len(H_INC)==145 and len(L_INC)==127, (len(H_INC), len(L_INC))

def read_fasta(path):
    out, name, buf = [], None, []
    for line in open(path):
        line=line.strip()
        if line.startswith(">"):
            if name: out.append((name, "".join(buf)))
            name, buf = line[1:].split()[0], []
        elif line: buf.append(line)
    if name: out.append((name, "".join(buf)))
    return out

def anarci_string(csv_path, inc, d):
    """Build DeepSP aligned string from an ANARCI CSV the way deepsp_predictor does."""
    res = {}
    with open(csv_path, newline="") as fh:
        for row in csv.DictReader(fh):
            s = ["-"]*len(inc)
            for col, val in row.items():
                if col in d and val not in ("", None):
                    s[d[col]] = val
            res[row["Name"]] = "".join(s)
    return res

def anarcii_key(pos_str):
    """'111A' -> (111,'A'); '112' -> (112,' '); '1' -> (1,' ')."""
    if pos_str[-1].isalpha():
        return (int(pos_str[:-1]), pos_str[-1])
    return (int(pos_str), " ")

def anarcii_string(numbering, inc, d):
    lut = {k: aa for k, aa in numbering}
    s = ["-"]*len(inc)
    for p in inc:
        k = anarcii_key(p)
        if k in lut:
            s[d[p]] = lut[k]
    return "".join(s)

def main():
    t0=time.time()
    h_seqs = read_fasta(f"{REPO}/seq_H.fasta")
    l_seqs = read_fasta(f"{REPO}/seq_L.fasta")
    print(f"H seqs: {len(h_seqs)}, L seqs: {len(l_seqs)}")
    exp_h = anarci_string(f"{REPO}/seq_aligned_H2_imgt.csv", H_INC, H_DICT)
    exp_l = anarci_string(f"{REPO}/seq_aligned_KL2_imgt.csv", L_INC, L_DICT)
    print("expected H len:", {len(v) for v in exp_h.values()}, "L len:", {len(v) for v in exp_l.values()})
    from anarcii import Anarcii
    model = Anarcii(seq_type="antibody", batch_size=32, cpu=True, verbose=False)
    print(f"model loaded in {time.time()-t0:.1f}s")
    t1=time.time()
    res_h = model.number([(f"{n}_H", s) for n, s in h_seqs])
    res_l = model.number([(f"{n}_L", s) for n, s in l_seqs])
    print(f"numbered {len(h_seqs)+len(l_seqs)} chains in {time.time()-t1:.1f}s")
    # anarcii returns dict keyed by the ids passed in
    def entries(res, seqs, suffix):
        assert len(res)==len(seqs), (len(res), len(seqs))
        return [res[f"{n}_{suffix}"] for n, _ in seqs]
    tot_mismatch=0; tot_pos=0; per_chain=[]
    for (name,_), entry in zip(h_seqs, entries(res_h, h_seqs, "H")):
        got = anarcii_string(entry["numbering"], H_INC, H_DICT)
        exp = exp_h[name]
        mm = [i for i,(a,b) in enumerate(zip(got,exp)) if a!=b]
        tot_mismatch+=len(mm); tot_pos+=len(exp)
        per_chain.append((name,"H",len(mm),mm[:10],entry.get("score"),entry.get("error")))
    for (name,_), entry in zip(l_seqs, entries(res_l, l_seqs, "L")):
        got = anarcii_string(entry["numbering"], L_INC, L_DICT)
        exp = exp_l[name]
        mm = [i for i,(a,b) in enumerate(zip(got,exp)) if a!=b]
        tot_mismatch+=len(mm); tot_pos+=len(exp)
        per_chain.append((name,"L",len(mm),mm[:10],entry.get("score"),entry.get("error")))
    for row in per_chain:
        print(row)
    print(f"TOTAL mismatches: {tot_mismatch} / {tot_pos} positions "
          f"({100.0*tot_mismatch/tot_pos:.3f}%) across 16 mAbs x (145+127)")
    print(f"total time: {time.time()-t0:.1f}s")

if __name__=="__main__":
    main()
