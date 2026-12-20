"""Early cycle-life prediction on the Severson et al. 2019 LFP/graphite fast-charge data.

Reads the three MATLAB v7.3 (HDF5) batch files, applies the authors' PUBLIC loading logic
(rdbraatz/data-driven-prediction-of-battery-cycle-life-before-capacity-degradation:
LoadData.m and Load Data.ipynb), extracts cycle<=100 features, fits elastic-net models on
log10(cycle life) and reports errors on the primary and secondary test sets.

WHAT IS FROM THE AUTHORS' PUBLIC CODE (data handling only):
  * continuation of batch-1 cells 0..4 in batch-2 cells 7,8,9,15,16 (appended, batch-2 copies dropped)
  * removal of batch-1 cells 8,10,12,13,22 (do not reach 80 %)
  * batch 3: drop cell 37, then cells with final QDischarge > 0.885, then positions [3,40,41] (1-based)
  * label: first position with QDischarge < 0.88, else (number of cycles + 1)
  * split: test = even indices of batch1+2 plus the last one; train = the odd ones; secondary = batch 3

WHAT IS MY OWN (the authors' modelling code needs an academic licence and is NOT public):
  * the features and the elastic-net fitting. They follow my recollection of the paper and are
    UNVERIFIED against it.  Names used: 'variance model' (1 feature) and 'discharge model' (6 features).
  * cycle positions: delta-Q = Qdlin at struct position 100 minus position 10 (1-based), taken by position
    in the struct (cycle 1 is absent from the structs, so position k may not be cycle k; the
    summary.cycle value at those positions is recorded in the output).
Everything random is seeded (SEED below).
"""
import hashlib
import json
import os
import platform
import random
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import scipy
import sklearn
from scipy.stats import kurtosis, skew
from sklearn.linear_model import ElasticNetCV
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler

SEED = 0
random.seed(SEED)
np.random.seed(SEED)

B2_CONT = [7, 8, 9, 15, 16]          # batch-2 cells that continue batch-1 cells 0..4
B2_EXPECT_LEN = [662, 981, 1060, 208, 482]   # appended cycle counts (authors' add_len, notebook)
B1_DROP = [8, 10, 12, 13, 22]
B3_DROP_FIRST = 37
B3_DROP_ENDCAP = 0.885
B3_DROP_POS = [2, 39, 40]            # 0-based of MATLAB [3, 40:41] on the reduced list
B3_NOTEBOOK_REMOVED = {2, 23, 32, 37, 42, 43}   # same cells as the Python notebook deletes
EOL = 0.88
POS10, POS100 = 9, 99                # 0-based struct positions of cycles 10 and 100


def sha256(path, chunk=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def _vec(x):
    return np.asarray(x).ravel()


def read_batch(path, tag):
    f = h5py.File(path, "r")
    b = f["batch"]
    n = b["summary"].shape[0]
    cells = []
    for i in range(n):
        s = f[b["summary"][i, 0]]
        qd = _vec(s["QDischarge"]).astype(float)
        cyc_no = _vec(s["cycle"]).astype(float)
        cyc = f[b["cycles"][i, 0]]
        nc = int(cyc["Qdlin"].shape[0])
        c = dict(batch=tag, orig=i, QD=qd, ncyc=nc, n_summary=int(qd.size),
                 summary_cycle_first=float(cyc_no[0]) if cyc_no.size else None)
        try:
            c["cl_file"] = float(_vec(f[b["cycle_life"][i, 0]])[0])
        except Exception:
            c["cl_file"] = None
        try:
            c["policy"] = "".join(chr(int(v)) for v in _vec(f[b["policy_readable"][i, 0]]))
        except Exception:
            c["policy"] = ""
        c["feat"] = None
        if nc >= POS100 + 1 and qd.size >= POS100 + 1:
            q10 = _vec(f[cyc["Qdlin"][POS10, 0]]).astype(float)
            q100 = _vec(f[cyc["Qdlin"][POS100, 0]]).astype(float)
            dq = q100 - q10
            c["summary_cycle_at_pos10"] = float(cyc_no[POS10]) if cyc_no.size > POS10 else None
            c["summary_cycle_at_pos100"] = float(cyc_no[POS100]) if cyc_no.size > POS100 else None
            with np.errstate(all="ignore"):
                feat = dict(
                    dq_min_log=float(np.log10(abs(np.min(dq)))),
                    dq_var_log=float(np.log10(abs(np.var(dq, ddof=1)))),
                    dq_skew_log=float(np.log10(abs(skew(dq)))),
                    dq_kurt_log=float(np.log10(abs(kurtosis(dq, fisher=False)))),
                    qd_cycle2=float(qd[1]),
                    qd_max_minus_cycle2=float(np.max(qd[:POS100 + 1]) - qd[1]),
                )
            c["feat"] = feat
            c["dq_len"] = int(dq.size)
        cells.append(c)
    keys = list(b.keys())
    f.close()
    return cells, keys


def label_of(c):
    qd = c["QD"]
    if qd[-1] < EOL:
        return int(np.argmax(qd < EOL)) + 1
    return c["ncyc"] + 1


def assemble(p1, p2, p3):
    log = {}
    b1, k1 = read_batch(p1, "b1")
    b2, k2 = read_batch(p2, "b2")
    b3, k3 = read_batch(p3, "b3")
    log["raw_counts"] = dict(b1=len(b1), b2=len(b2), b3=len(b3))
    log["h5_batch_fields"] = k1

    log["continuation_appended_lengths"] = [b2[j]["ncyc"] for j in B2_CONT]
    log["continuation_expected_lengths"] = B2_EXPECT_LEN
    log["continuation_len_matches_authors"] = [b2[j]["ncyc"] == e for j, e in zip(B2_CONT, B2_EXPECT_LEN)]
    for i, j in enumerate(B2_CONT):
        b1[i]["QD"] = np.concatenate([b1[i]["QD"], b2[j]["QD"]])
        b1[i]["ncyc"] += b2[j]["ncyc"]
        if b1[i]["cl_file"] is not None:
            b1[i]["cl_file"] += B2_EXPECT_LEN[i]
        b1[i]["continued_from_b2_orig"] = j
    b2 = [c for k, c in enumerate(b2) if k not in B2_CONT]
    b1 = [c for k, c in enumerate(b1) if k not in B1_DROP]

    n3_raw = len(b3)
    removed3 = []
    t = [c for c in b3]
    removed3.append(t[B3_DROP_FIRST]["orig"])
    del t[B3_DROP_FIRST]
    rind = [c for c in t if c["QD"][-1] > B3_DROP_ENDCAP]
    removed3 += [c["orig"] for c in rind]
    t = [c for c in t if c["QD"][-1] <= B3_DROP_ENDCAP]
    removed3 += [t[p]["orig"] for p in B3_DROP_POS]
    t = [c for k, c in enumerate(t) if k not in B3_DROP_POS]
    b3 = t
    log["batch3_removed_orig_idx"] = sorted(removed3)
    log["batch3_removed_matches_notebook"] = (set(removed3) == B3_NOTEBOOK_REMOVED)

    combined = b1 + b2 + b3
    n1, n2, n3 = len(b1), len(b2), len(b3)
    n12 = n1 + n2
    for c in combined:
        c["label"] = label_of(c)
    idx_test = list(range(0, n12, 2)) + [n12 - 1]
    idx_train = [i for i in range(n12) if i not in idx_test]
    idx_sec = list(range(n12, n12 + n3))
    log["counts_after_authors_cleaning"] = dict(b1=n1, b2=n2, b3=n3, total=len(combined),
                                               primary_train=len(idx_train), primary_test=len(idx_test),
                                               secondary_test=len(idx_sec))
    log["counts_match_recollection_41_43_40"] = (len(idx_train), len(idx_test), len(idx_sec)) == (41, 43, 40)
    log["split_rule_note"] = ("test = even indices of batch1+2 plus the last of them (authors' index 83 when "
                              "batch1+2 has 84 cells); train = remaining; secondary = batch 3")
    for name, idx in [("train", idx_train), ("test", idx_test), ("secondary", idx_sec)]:
        for i in idx:
            combined[i]["split"] = name
    diffs = [(c["label"] - c["cl_file"]) for c in combined if c["cl_file"] is not None]
    log["label_minus_file_cycle_life"] = dict(n=len(diffs), n_nonzero=int(np.sum(np.abs(diffs) > 0)),
                                              max_abs=float(np.max(np.abs(diffs))) if diffs else None,
                                              n_abs_gt1=int(np.sum(np.abs(diffs) > 1)))
    return combined, log


VAR_FEATS = ["dq_var_log"]
DIS_FEATS = ["dq_min_log", "dq_var_log", "dq_skew_log", "dq_kurt_log", "qd_cycle2", "qd_max_minus_cycle2"]


def metrics(y_true_log, y_pred_log):
    yt = 10 ** np.asarray(y_true_log)
    yp = 10 ** np.asarray(y_pred_log)
    return dict(
        n=int(yt.size),
        mean_abs_percent_error_cycles=float(np.mean(np.abs(yp - yt) / yt) * 100.0),
        rmse_cycles=float(np.sqrt(np.mean((yp - yt) ** 2))),
        rmse_log10_cycles=float(np.sqrt(np.mean((np.asarray(y_pred_log) - np.asarray(y_true_log)) ** 2))),
    )


def train_eval(cells, feats, name):
    usable = [c for c in cells if c["feat"] is not None and all(np.isfinite(c["feat"][k]) for k in feats)
              and c["label"] >= 100]
    out = dict(model=name, features=feats)
    sets = {s: [c for c in usable if c["split"] == s] for s in ("train", "test", "secondary")}
    out["n_usable"] = {s: len(v) for s, v in sets.items()}
    out["n_dropped"] = {s: sum(1 for c in cells if c["split"] == s) - len(sets[s]) for s in sets}
    X = {s: np.array([[c["feat"][k] for k in feats] for c in v]) for s, v in sets.items()}
    y = {s: np.log10([c["label"] for c in v]) for s, v in sets.items()}
    sc = StandardScaler().fit(X["train"])
    cv = KFold(n_splits=4, shuffle=True, random_state=SEED)
    m = ElasticNetCV(l1_ratio=[0.1, 0.5, 0.7, 0.9, 0.95, 0.99, 1.0], alphas=100, cv=cv,   # scikit-learn 1.10: an int means "this many alphas" (n_alphas was removed)
                     random_state=SEED, max_iter=200000, tol=1e-6)
    m.fit(sc.transform(X["train"]), y["train"])
    out["alpha"] = float(m.alpha_)
    out["l1_ratio"] = float(m.l1_ratio_)
    out["coef_standardised"] = dict(zip(feats, [float(v) for v in m.coef_]))
    out["intercept_log10"] = float(m.intercept_)
    preds = {}
    out["metrics"] = {}
    for s in ("train", "test", "secondary"):
        p = m.predict(sc.transform(X[s]))
        preds[s] = p
        out["metrics"][s] = metrics(y[s], p)
    base = float(np.mean(y["train"]))
    out["trivial_baseline_predict_train_mean_log10"] = {s: metrics(y[s], np.full_like(y[s], base)) for s in ("test", "secondary")}
    out["predictions"] = {s: [dict(batch=c["batch"], orig=c["orig"], true=int(c["label"]), pred=float(10 ** p))
                              for c, p in zip(sets[s], preds[s])] for s in sets}
    return out


def main(p1, p2, p3, outdir, sha_file=None, tag=""):
    t0 = time.time()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cells, log = assemble(p1, p2, p3)
    log["time_assemble_s"] = time.time() - t0
    hdr = []
    for c in cells:
        if c["feat"] is None:
            hdr.append(f"{c['batch']}#{c['orig']}: <100 cycles in struct")
    log["cells_without_features"] = hdr
    log["summary_cycle_first_values"] = sorted(set(c["summary_cycle_first"] for c in cells if c["summary_cycle_first"] is not None))
    log["summary_cycle_at_pos10_values"] = sorted(set(c.get("summary_cycle_at_pos10") for c in cells if c.get("summary_cycle_at_pos10") is not None))
    log["summary_cycle_at_pos100_values"] = sorted(set(c.get("summary_cycle_at_pos100") for c in cells if c.get("summary_cycle_at_pos100") is not None))
    log["dq_vector_lengths"] = sorted(set(c.get("dq_len") for c in cells if c.get("dq_len") is not None))
    log["n_summary_vs_ncyc_mismatch"] = sum(1 for c in cells if c["n_summary"] != c["ncyc"] and "continued_from_b2_orig" not in c)
    # Stop BEFORE fitting if the authors' cleaning is not reproduced (never report numbers from a mis-cleaned set).
    checks = dict(
        continuation_lengths=all(log["continuation_len_matches_authors"]),
        batch3_removed_matches_notebook=log["batch3_removed_matches_notebook"],
        split_sizes_41_43_40=log["counts_match_recollection_41_43_40"],
        no_cell_without_features=not hdr,
    )
    log["strict_checks"] = checks
    if not all(checks.values()):
        (outdir / f"loading_FAILED_checks{tag}.json").write_text(json.dumps(log, indent=1, default=str))
        print("STRICT CHECK FAILED:", checks, file=sys.stderr)
        sys.exit(3)
    res = dict(seed=SEED, versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                                        sklearn=sklearn.__version__, h5py=h5py.__version__),
               machine=platform.machine(), loading=log)
    if sha_file and Path(sha_file).exists():
        res["files"] = json.loads(Path(sha_file).read_text())
    res["variance_model"] = train_eval(cells, VAR_FEATS, "variance model (my reimplementation, unverified vs paper)")
    res["discharge_model"] = train_eval(cells, DIS_FEATS, "discharge model (my reimplementation, unverified vs paper)")
    res["time_total_s"] = time.time() - t0
    (outdir / f"severson_results{tag}.json").write_text(json.dumps(res, indent=1, default=str))
    slim = [dict(batch=c["batch"], orig=c["orig"], split=c["split"], label=c["label"], cl_file=c["cl_file"],
                 ncyc=c["ncyc"], policy=c["policy"], feat=c["feat"]) for c in cells]
    (outdir / f"severson_cells{tag}.json").write_text(json.dumps(slim, indent=1))
    print(json.dumps({k: res[k] for k in ("loading",)}, indent=1, default=str))
    for m in ("variance_model", "discharge_model"):
        r = res[m]
        print(m, "n_usable", r["n_usable"], "dropped", r["n_dropped"], "alpha", r["alpha"], "l1", r["l1_ratio"])
        for s in ("train", "test", "secondary"):
            print("  ", s, r["metrics"][s])
        print("   trivial baseline:", r["trivial_baseline_predict_train_mean_log10"])
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], a[3], sha_file=(a[4] if len(a) > 4 else None))
