"""Stage 1: ANARCII numbering to DeepSP aligned strings.

Reads a CSV with columns Name, Heavy_Chain, Light_Chain (variable region
sequences; full-length chains also accepted, constant region residues past
IMGT 128 are dropped by the inclusion lists). Numbers every chain with
ANARCII (IMGT) and builds the fixed DeepSP aligned string per antibody:
145 heavy positions + 127 light positions, gaps as '-'.

Validation: against the repo's own ANARCI output
(experiments/deepsp/repo/seq_aligned_H2_imgt.csv and
seq_aligned_KL2_imgt.csv) this port scores 0 mismatches in 4352 positions
across the 16 repo mAbs, both chains. See anarcii_validate.py.

Run with the v2cpu venv (has anarcii 2.0.8 + torch CPU).
Usage: python number_aligned.py <input.csv> <output.csv>
"""
import csv
import sys
import time

H_INC = [str(i) for i in range(1, 111)] + ["111", "111A", "111B", "111C", "111D",
        "111E", "111F", "111G", "111H", "112I", "112H", "112G", "112F", "112E",
        "112D", "112C", "112B", "112A", "112"] + [str(i) for i in range(113, 129)]
L_INC = [str(i) for i in range(1, 128)]
H_DICT = {p: i for i, p in enumerate(H_INC)}
L_DICT = {p: i for i, p in enumerate(L_INC)}
assert len(H_INC) == 145 and len(L_INC) == 127


def key_of(pos_str):
    if pos_str[-1].isalpha():
        return (int(pos_str[:-1]), pos_str[-1])
    return (int(pos_str), " ")


def aligned_string(numbering, inc, d):
    lut = {k: aa for k, aa in numbering}
    s = ["-"] * len(inc)
    for p in inc:
        k = key_of(p)
        if k in lut:
            s[d[p]] = lut[k]
    return "".join(s)


def main():
    inp, outp = sys.argv[1], sys.argv[2]
    with open(inp, newline="") as fh:
        rows = list(csv.DictReader(fh))
    print(f"input rows: {len(rows)}")
    t0 = time.time()
    from anarcii import Anarcii
    model = Anarcii(seq_type="antibody", batch_size=32, cpu=True, verbose=False)
    print(f"model loaded in {time.time() - t0:.1f}s")
    t1 = time.time()
    res_h = model.number([(f"{r['Name']}_H", r["Heavy_Chain"]) for r in rows])
    res_l = model.number([(f"{r['Name']}_L", r["Light_Chain"]) for r in rows])
    print(f"numbered {2 * len(rows)} chains in {time.time() - t1:.1f}s")
    errors = 0
    with open(outp, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Name", "aligned", "H_score", "L_score", "H_error", "L_error"])
        for r in rows:
            eh = res_h[f"{r['Name']}_H"]
            el = res_l[f"{r['Name']}_L"]
            if eh.get("error") or el.get("error"):
                errors += 1
            hs = aligned_string(eh["numbering"], H_INC, H_DICT)
            ls = aligned_string(el["numbering"], L_INC, L_DICT)
            assert len(hs) == 145 and len(ls) == 127
            w.writerow([r["Name"], hs + ls, eh.get("score"), el.get("score"),
                        eh.get("error"), el.get("error")])
    print(f"wrote {outp}, chains with errors: {errors}, total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
