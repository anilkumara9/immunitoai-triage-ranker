"""Numpy fallback inference for the DeepSP Conv1D models.

Fallback only: used if tf_keras cannot load the Keras 2 era model files
under TF 2.22. Implements exactly the layers in the repo JSON configs:
Conv1D (valid, relu), BatchNormalization (inference mode, moving stats,
epsilon from config), Dropout (identity at inference), MaxPooling1D
(pool 2, stride 2, valid), Flatten, Dense (relu / linear). Weights are
read straight from the repo .h5 files. One-hot encoding matches
deepsp_predictor.py.

Usage: python predict_numpy.py <aligned.csv> <output.csv>
"""
import csv
import json
import os
import sys

import h5py
import numpy as np

MODELS_DIR = "/home/hatch/workspace/immunitoai-triage-ranker/experiments/deepsp/repo/DeepSP_models"
ORDER = "ACDEFGHIKLMNPQRSTVWY-"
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


def one_hot(s):
    d = {c: i for i, c in enumerate(ORDER)}
    x = np.zeros((len(d), len(s)), dtype=np.float32)
    x[[d[c] for c in s], range(len(s))] = 1.0
    return x


def load_weights(h5_path):
    w = {}
    with h5py.File(h5_path, "r") as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                parts = name.split("/")
                layer = parts[0]
                pname = parts[-1].split(":")[0]
                w[(layer, pname)] = np.asarray(obj)
        f.visititems(visit)
    return w


def conv1d(x, kernel, bias):
    # x: (N, L, C_in), kernel: (K, C_in, C_out) TF layout, valid, stride 1
    k = kernel.shape[0]
    n, length, _ = x.shape
    out_len = length - k + 1
    win = np.lib.stride_tricks.sliding_window_view(x, k, axis=1)
    # win: (N, out_len, C_in, K) -> transpose to (N, out_len, K, C_in)
    win = np.transpose(win, (0, 1, 3, 2))
    y = np.einsum("nlkc,kco->nlo", win, kernel) + bias
    return y


def forward(x, layers, weights):
    for layer in layers:
        cls = layer["class_name"]
        cfg = layer["config"]
        name = cfg["name"]
        if cls == "InputLayer":
            continue
        if cls == "Conv1D":
            y = conv1d(x, weights[(name, "kernel")], weights[(name, "bias")])
            x = np.maximum(y, 0) if cfg.get("activation") == "relu" else y
        elif cls == "BatchNormalization":
            gamma = weights[(name, "gamma")]
            beta = weights[(name, "beta")]
            mean = weights[(name, "moving_mean")]
            var = weights[(name, "moving_variance")]
            eps = cfg.get("epsilon", 0.001)
            x = gamma * (x - mean) / np.sqrt(var + eps) + beta
        elif cls == "Dropout":
            pass
        elif cls == "MaxPooling1D":
            pool = cfg["pool_size"][0]
            stride = cfg["strides"][0]
            n, length, c = x.shape
            out_len = (length - pool) // stride + 1
            x = x[:, : out_len * stride, :].reshape(n, out_len, stride, c).max(axis=2)
        elif cls == "Flatten":
            x = x.reshape(x.shape[0], -1)
        elif cls == "Dense":
            y = x @ weights[(name, "kernel")] + weights[(name, "bias")]
            x = np.maximum(y, 0) if cfg.get("activation") == "relu" else y
        else:
            raise ValueError(f"unsupported layer {cls}")
    return x


def predict_one(json_name, h5_name, X):
    with open(os.path.join(MODELS_DIR, json_name)) as fh:
        arch = json.load(fh)
    weights = load_weights(os.path.join(MODELS_DIR, h5_name))
    return forward(X, arch["config"]["layers"], weights)


def main():
    inp, outp = sys.argv[1], sys.argv[2]
    with open(inp, newline="") as fh:
        rows = list(csv.DictReader(fh))
    names = [r["Name"] for r in rows]
    seqs = [r["aligned"] for r in rows]
    assert all(len(s) == 272 for s in seqs)
    X = np.transpose(np.asarray([one_hot(s) for s in seqs]), (0, 2, 1)).astype(np.float32)
    sap = predict_one("Conv1D_regressionSAPpos.json", "Conv1D_regression_SAPpos.h5", X)
    neg = predict_one("Conv1D_regressionSCMneg.json", "Conv1D_regression_SCMneg.h5", X)
    pos = predict_one("Conv1D_regressionSCMpos.json", "Conv1D_regression_SCMpos.h5", X)
    assert sap.shape == (len(rows), 10) and neg.shape == (len(rows), 10) and pos.shape == (len(rows), 10)
    assert np.isfinite(sap).all() and np.isfinite(neg).all() and np.isfinite(pos).all()
    with open(outp, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(FEATURES)
        for i, n in enumerate(names):
            w.writerow([n] + [f"{v:.6g}" for v in
                              list(sap[i]) + list(neg[i]) + list(pos[i])])
    print(f"wrote {outp} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
