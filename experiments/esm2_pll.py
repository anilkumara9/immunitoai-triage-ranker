"""ESM-2 pseudo-log-likelihood experiment, v3.

Loads esm2_t6_8M_UR50D (and optionally esm2_t12_35M_UR50D), computes
mean per-residue PLL for each Jain VH sequence by masking one position
at a time across the whole batch, then correlates PLL with each Jain
assay. No weights are fitted. PLL is a naturalness score, not a
developability predictor, and it is reported as such.

Run from the repo root with the v2cpu venv python:
  /home/hatch/.venvs/v2cpu/bin/python experiments/esm2_pll.py [--model t6|t12] [--only 137|2024] [--out-prefix esm2_t12]

Writes results/<prefix>_jain137.csv and results/<prefix>_jain2024.csv.
Default prefix esm2 keeps the t6 filenames. Use a different prefix for t12
so the t6 files are never overwritten. Results are written to a partial
CSV after each chunk of sequences, so a restart with --resume loses no
finished work.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"

ASSAYS_137 = {
    "HIC": "jain2017biophyscial_HICRT.csv",
    "ACSINS": "jain2017biophysical_ACSINS.csv",
    "CSIBLI": "jain2017biophysical_CSIBLI.csv",
    "SAS": "jain2017biophysical_SAS.csv",
    "SGACSINS": "jain2017biophysical_SGACSINS.csv",
}
ASSAYS_2024 = {
    "HIC": "jain2024assessment_HIC.csv",
    "ACSINS": "jain2024assessment_ACSINS.csv",
}


def load_assays(files: dict[str, str]) -> list[dict]:
    merged: dict[tuple[str, str], dict] = {}
    for assay, fname in files.items():
        with open(RAW / fname) as handle:
            for row in csv.DictReader(handle):
                key = (row["heavy"], row["light"])
                value_col = [k for k in row if k not in ("heavy", "light", "fitness")][0]
                merged.setdefault(key, {"heavy": row["heavy"], "light": row["light"]})[assay] = float(
                    row[value_col]
                )
    return list(merged.values())


def compute_pll(model, alphabet, batch_converter, seqs: list[str], label: str) -> list[dict]:
    import torch

    t0 = time.time()
    n = len(seqs)
    max_len = max(len(s) for s in seqs)
    sums = [0.0] * n
    counts = [0] * n
    data = [(str(i), s) for i, s in enumerate(seqs)]
    with torch.no_grad():
        for pos in range(max_len):
            idxs = [i for i, s in enumerate(seqs) if pos < len(s)]
            if not idxs:
                continue
            masked = []
            for i in idxs:
                s = seqs[i]
                masked.append((str(i), s[:pos] + "<mask>" + s[pos + 1:]))
            _, _, tokens = batch_converter(masked)
            out = model(tokens, repr_layers=[], return_contacts=False)
            log_probs = torch.log_softmax(out["logits"], dim=-1)
            for j, i in enumerate(idxs):
                tok = alphabet.get_idx(seqs[i][pos])
                # token index 1 is BOS, so residue pos sits at column pos + 1
                sums[i] += float(log_probs[j, pos + 1, tok])
                counts[i] += 1
            if pos % 20 == 0 or pos == max_len - 1:
                print(f"  {label}: pos {pos + 1}/{max_len}, {time.time() - t0:.0f}s", flush=True)
    elapsed = time.time() - t0
    print(f"  {label}: done {n} seqs in {elapsed:.1f}s ({elapsed / n:.2f}s per seq)", flush=True)
    return [
        {"pll_mean": sums[i] / counts[i], "pll_total": sums[i], "n_residues": counts[i]}
        for i in range(n)
    ]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", choices=["t6", "t12"], default="t6")
    ap.add_argument("--only", choices=["137", "2024", "both"], default="both")
    ap.add_argument("--out-prefix", default="esm2",
                    help="filename prefix, e.g. esm2_t12, so t6 files are not overwritten")
    ap.add_argument("--chunk-size", type=int, default=32,
                    help="sequences per chunk, smaller uses less RAM")
    ap.add_argument("--resume", action="store_true",
                    help="skip sequences already in the partial CSV")
    args = ap.parse_args()

    import esm
    import torch

    torch.set_num_threads(4)
    name = "esm2_t6_8M_UR50D" if args.model == "t6" else "esm2_t12_35M_UR50D"
    print(f"loading {name} ...", flush=True)
    t0 = time.time()
    model, alphabet = getattr(esm.pretrained, name)()
    model.eval()
    print(f"model loaded in {time.time() - t0:.1f}s", flush=True)
    batch_converter = alphabet.get_batch_converter()

    out_dir = ROOT / "results"
    out_dir.mkdir(exist_ok=True)
    summary: dict = {"model": name, "sets": {}}
    for key, files, fname in (
        ("137", ASSAYS_137, f"{args.out_prefix}_jain137.csv"),
        ("2024", ASSAYS_2024, f"{args.out_prefix}_jain2024.csv"),
    ):
        if args.only != "both" and args.only != key:
            continue
        rows = load_assays(files)
        print(f"Jain {key}: {len(rows)} antibodies", flush=True)
        cols = ["heavy", "light", "pll_mean", "pll_total", "n_residues"] + list(files)
        partial = out_dir / f"{args.out_prefix}_jain{key}.partial.csv"
        done: set[str] = set()
        if args.resume and partial.exists():
            with open(partial) as handle:
                done = {r["heavy"] for r in csv.DictReader(handle)}
            print(f"  resuming: {len(done)} of {len(rows)} already done", flush=True)
        elif partial.exists():
            partial.unlink()
        todo = [r for r in rows if r["heavy"] not in done]
        with open(partial, "a", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=cols)
            if not done:
                writer.writeheader()
            for start in range(0, len(todo), args.chunk_size):
                chunk = todo[start:start + args.chunk_size]
                plls = compute_pll(model, alphabet, batch_converter,
                                   [r["heavy"] for r in chunk],
                                   f"Jain {key} VH [{start + 1}-{start + len(chunk)} of {len(todo)}]")
                for row, pll in zip(chunk, plls):
                    writer.writerow(
                        {"heavy": row["heavy"], "light": row["light"], **pll,
                         **{a: row[a] for a in files}}
                    )
                handle.flush()
                print(f"  Jain {key}: {start + len(chunk)}/{len(todo)} saved to {partial.name}",
                      flush=True)
        path = out_dir / fname
        partial.replace(path)
        print(f"wrote {path}", flush=True)
        summary["sets"][key] = {"n": len(rows), "file": fname}
    with open(out_dir / f"{args.out_prefix}_{args.model}_summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
