"""Stage 2: DeepSP descriptor inference from aligned strings.

Reads a CSV with columns Name, aligned (272 chars: 145 heavy + 127 light,
IMGT, gaps as '-'), one-hot encodes over 21 symbols in the repo predictor's
order, loads the three repo Conv1D models (JSON architecture + .h5 weights)
with tf_keras (Keras 2 API on top of TF 2.x), and writes the 30 descriptors.

The pinned stack (TF 2.12 / Keras 2.12 / Python 3.11) cannot install on this
VM (Python 3.12 only, no 3.11 available). This uses the closest installable
CPU stack; exact versions are recorded in results/deepsp_v3.md.

Usage: python predict_deepsp.py <aligned.csv> <output.csv>
"""
import csv
import os
import sys
import time

os.environ["TF_ENABLE_ONEDNN_OPTS"] = "0"
os.environ["TF_CPP_MIN_LOG_LEVEL"] = "1"

import numpy as np

MODELS_DIR = "/home/hatch/workspace/immunitoai-triage-ranker/experiments/deepsp/repo/DeepSP_models"
FEATURES = ["Name",
    "SAP_pos_CDRH1", "SAP_pos_CDRH2", "SAP_pos_CDRH3", "SAP_pos_CDRL1",
    "SAP_pos_CDRL2", "SAP_pos_CDRL3", "SAP_pos_CDR", "SAP_pos_Hv",
    "SAP_pos_Lv", "SAP_pos_Fv",
    "SCM_neg_CDRH1", "SCM_neg_CDRH2", "SCM_neg_CDRH3", "SCM_neg_CDRL1",
    "SCM_neg_CDRL2", "SCM_neg_CDRL3", "SCM_neg_CDR", "SCM_neg_Hv",
    "SCM_neg_Lv", "SCM_neg_Fv",
    "SCM_pos_CDRH1", "SCM_pos_CDRH2", "SCM_pos_CDRH3", "SCM_pos_CDRL1",
    "SCM_pos_CDRL2", "SCM_pos_CDRL3", "SCM_pos_CDR", "SCM_pos_Hv",
    "SCM_pos_Lv", "SCM_pos_Fv"]
ORDER = "ACDEFGHIKLMNPQRSTVWY-"


def one_hot(s):
    d = {c: i for i, c in enumerate(ORDER)}
    x = np.zeros((len(d), len(s)), dtype=np.float32)
    idx = [d[c] for c in s]
    x[idx, range(len(s))] = 1.0
    return x


def load_model(json_name, h5_name):
    from tf_keras.models import model_from_json
    with open(os.path.join(MODELS_DIR, json_name)) as fh:
        model = model_from_json(fh.read())
    model.load_weights(os.path.join(MODELS_DIR, h5_name))
    model.compile(optimizer="adam", loss="mae", metrics=["mae"])
    return model


def main():
    inp, outp = sys.argv[1], sys.argv[2]
    with open(inp, newline="") as fh:
        rows = list(csv.DictReader(fh))
    names = [r["Name"] for r in rows]
    seqs = [r["aligned"] for r in rows]
    assert all(len(s) == 272 for s in seqs), "aligned strings must be 272 chars"
    assert all(set(s) <= set(ORDER) for s in seqs), "unexpected symbol in aligned strings"
    t0 = time.time()
    X = np.transpose(np.asarray([one_hot(s) for s in seqs]), (0, 2, 1))
    print(f"one-hot {X.shape} in {time.time() - t0:.1f}s")
    t1 = time.time()
    sap = load_model("Conv1D_regressionSAPpos.json", "Conv1D_regression_SAPpos.h5").predict(X, verbose=0)
    print(f"SAPpos predicted in {time.time() - t1:.1f}s")
    t1 = time.time()
    neg = load_model("Conv1D_regressionSCMneg.json", "Conv1D_regression_SCMneg.h5").predict(X, verbose=0)
    print(f"SCMneg predicted in {time.time() - t1:.1f}s")
    t1 = time.time()
    pos = load_model("Conv1D_regressionSCMpos.json", "Conv1D_regression_SCMpos.h5").predict(X, verbose=0)
    print(f"SCMpos predicted in {time.time() - t1:.1f}s")
    assert sap.shape == (len(rows), 10) and neg.shape == (len(rows), 10) and pos.shape == (len(rows), 10)
    assert np.isfinite(sap).all() and np.isfinite(neg).all() and np.isfinite(pos).all()
    with open(outp, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(FEATURES)
        for i, n in enumerate(names):
            w.writerow([n] + [f"{v:.6g}" for v in
                              list(sap[i]) + list(neg[i]) + list(pos[i])])
    print(f"wrote {outp} ({len(rows)} rows, 30 descriptors), total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
