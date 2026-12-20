"""Severson early-cycle-life pipeline, v2: adds ONE pre-declared cleaning rule and diagnostics.
v1 (severson_pipeline.py, job 34613) is left untouched and is imported for the shared pieces
(constants, cycle-life label, error metrics, elastic-net fitting).

RULE (fixed by the repository owner BEFORE this run, applied identically to all 124 cells before any feature is computed):
    drop any cycle in 1..100 whose discharge capacity (summary.QDischarge) is > 1.2 Ah or < 0.5 Ah,
    then recompute the features from the remaining cycles.
Choices I had to make that the rule does not spell out (fixed here, before running on real data):
    * a non-finite QDischarge is also dropped (counted separately; reported if it ever happens)
    * reference cycles for the features: cycle 2 -> first retained cycle >= 2; cycle 10 -> first retained cycle >= 10;
      cycle 100 -> last retained cycle <= 100.  Every cell where a reference cycle moves is reported.
    * qd_max_minus_cycle2 = max over the RETAINED cycles 1..100 minus the capacity at the (retained) reference-2 cycle
    * cycle-life LABELS are NOT changed by the rule (authors' label rule, as in v1).
The same job also recomputes the UNFILTERED features, so that run 34613 can be checked for exact reproduction.
"""
import csv
import json
import platform
import sys
import time
from pathlib import Path

import h5py
import numpy as np
import scipy
import sklearn
from scipy.stats import kurtosis, skew

import severson_pipeline as v1
from severson_pipeline import (B1_DROP, B2_CONT, B2_EXPECT_LEN, B3_DROP_ENDCAP, B3_DROP_FIRST, B3_DROP_POS,
                               B3_NOTEBOOK_REMOVED, SEED, _vec, label_of, sha256)

QD_LO, QD_HI = 0.5, 1.2
N_EARLY = 100
STRUCT_VARS = ["I", "Qc", "Qd", "Qdlin", "T", "Tdlin", "V", "discharge_dQdV", "t"]
GLITCH_CELLS = [("b1", 0), ("b1", 18)]


def _stats(a):
    a = np.asarray(a, dtype=float).ravel()
    if a.size == 0:
        return dict(n=0)
    fin = np.isfinite(a)
    return dict(n=int(a.size), min=float(a[fin].min()) if fin.any() else None, max=float(a[fin].max()) if fin.any() else None,
                mean=float(a[fin].mean()) if fin.any() else None, n_nonfinite=int((~fin).sum()), n_zero=int((a == 0).sum()))


def compute_features(qd100, qdl, valid, cyc_no):
    idx = np.flatnonzero(valid)
    if idx.size == 0:
        return None, None
    p2 = idx[idx >= 1]
    p10 = idx[idx >= 9]
    p100 = idx[idx <= N_EARLY - 1]
    if not (p2.size and p10.size and p100.size):
        return None, None
    p2, p10, p100 = int(p2[0]), int(p10[0]), int(p100[-1])
    if p100 <= p10:
        return None, None
    dq = qdl[p100] - qdl[p10]
    with np.errstate(all="ignore"):
        feat = dict(
            dq_min_log=float(np.log10(abs(np.min(dq)))),
            dq_var_log=float(np.log10(abs(np.var(dq, ddof=1)))),
            dq_skew_log=float(np.log10(abs(skew(dq)))),
            dq_kurt_log=float(np.log10(abs(kurtosis(dq, fisher=False)))),
            qd_cycle2=float(qd100[p2]),
            qd_max_minus_cycle2=float(np.max(qd100[idx]) - qd100[p2]),
        )
    refs = dict(cycle_ref2=float(cyc_no[p2]), cycle_ref10=float(cyc_no[p10]), cycle_ref100=float(cyc_no[p100]))
    return feat, refs


def read_batch(path, tag):
    f = h5py.File(path, "r")
    b = f["batch"]
    n = b["summary"].shape[0]
    cells = []
    for i in range(n):
        s = f[b["summary"][i, 0]]
        sm = {k: _vec(s[k]).astype(float) for k in ["IR", "QCharge", "Tavg", "Tmin", "Tmax", "chargetime", "QDischarge", "cycle"]}
        qd = sm["QDischarge"]
        cyc = f[b["cycles"][i, 0]]
        nc = int(cyc["Qdlin"].shape[0])
        c = dict(batch=tag, orig=i, QD=qd, ncyc=nc, n_summary=int(qd.size),
                 summary_cycle_first=float(sm["cycle"][0]) if sm["cycle"].size else None)
        try:
            c["cl_file"] = float(_vec(f[b["cycle_life"][i, 0]])[0])
        except Exception:
            c["cl_file"] = None
        try:
            c["policy"] = "".join(chr(int(v)) for v in _vec(f[b["policy_readable"][i, 0]]))
        except Exception:
            c["policy"] = ""
        c["feat_raw"] = c["feat_filt"] = None
        if nc >= N_EARLY and qd.size >= N_EARLY:
            qd100 = qd[:N_EARLY]
            cno = sm["cycle"][:N_EARLY]
            qdl = [_vec(f[cyc["Qdlin"][j, 0]]).astype(float) for j in range(N_EARLY)]
            lens = sorted(set(len(x) for x in qdl))
            c["qdlin_lengths"] = lens
            fin = np.isfinite(qd100)
            valid = fin & (qd100 >= QD_LO) & (qd100 <= QD_HI)
            c["n_nonfinite_qd"] = int((~fin).sum())
            c["removed"] = [dict(cycle=float(cno[p]), position=int(p), QDischarge=float(qd100[p])) for p in np.flatnonzero(~valid)]
            c["n_removed"] = len(c["removed"])
            c["n_removed_excl_cycle1"] = int(sum(1 for p in np.flatnonzero(~valid) if cno[p] != 1))
            c["feat_raw"], c["refs_raw"] = compute_features(qd100, qdl, np.ones(N_EARLY, bool), cno)
            c["feat_filt"], c["refs_filt"] = compute_features(qd100, qdl, valid, cno)
            c["qd100"] = [float(x) for x in qd100]
            c["qdlin_max100"] = [float(np.nanmax(x)) if np.isfinite(x).any() else None for x in qdl]
            c["qdlin_nonfinite100"] = [int((~np.isfinite(x)).sum()) for x in qdl]
            c["sm100"] = {k: [float(x) for x in sm[k][:N_EARLY]] for k in ["cycle", "QCharge", "IR", "Tavg", "chargetime"]}
            # what do the first three struct positions hold?  (cycle-1 question)
            d = {}
            for j in range(3):
                dj = dict(summary=dict(cycle=float(sm["cycle"][j]), QDischarge=float(qd[j]), QCharge=float(sm["QCharge"][j]),
                                       IR=float(sm["IR"][j]), Tavg=float(sm["Tavg"][j]), chargetime=float(sm["chargetime"][j])))
                for var in STRUCT_VARS:
                    try:
                        dj[var] = _stats(f[cyc[var][j, 0]][()])
                    except Exception as e:
                        dj[var] = dict(error=type(e).__name__)
                d[f"position_{j}"] = dj
            c["struct_first3"] = d
        cells.append(c)
    keys = list(b.keys())
    f.close()
    return cells, keys


def assemble(p1, p2, p3):
    log = {}
    b1, k1 = read_batch(p1, "b1")
    b2, k2 = read_batch(p2, "b2")
    b3, k3 = read_batch(p3, "b3")
    log["raw_counts"] = dict(b1=len(b1), b2=len(b2), b3=len(b3))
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
    removed3 = []
    t = list(b3)
    removed3.append(t[B3_DROP_FIRST]["orig"])
    del t[B3_DROP_FIRST]
    removed3 += [c["orig"] for c in t if c["QD"][-1] > B3_DROP_ENDCAP]
    t = [c for c in t if c["QD"][-1] <= B3_DROP_ENDCAP]
    removed3 += [t[p]["orig"] for p in B3_DROP_POS]
    b3 = [c for k, c in enumerate(t) if k not in B3_DROP_POS]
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
    log["counts_after_authors_cleaning"] = dict(b1=n1, b2=n2, b3=n3, total=len(combined), primary_train=len(idx_train),
                                               primary_test=len(idx_test), secondary_test=len(idx_sec))
    log["counts_match_recollection_41_43_40"] = (len(idx_train), len(idx_test), len(idx_sec)) == (41, 43, 40)
    for name, idx in [("train", idx_train), ("test", idx_test), ("secondary", idx_sec)]:
        for i in idx:
            combined[i]["split"] = name
    diffs = [(c["label"] - c["cl_file"]) for c in combined if c["cl_file"] is not None]
    log["label_minus_file_cycle_life"] = dict(n=len(diffs), n_nonzero=int(np.sum(np.abs(diffs) > 0)))
    return combined, log


def main(p1, p2, p3, outdir, sha_file=None):
    t0 = time.time()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    cells, log = assemble(p1, p2, p3)
    log["time_assemble_s"] = time.time() - t0
    no_feat = [f"{c['batch']}#{c['orig']}" for c in cells if c["feat_raw"] is None or c["feat_filt"] is None]
    log["cells_without_features_raw_or_filtered"] = no_feat
    checks = dict(continuation_lengths=all(log["continuation_len_matches_authors"]),
                  batch3_removed_matches_notebook=log["batch3_removed_matches_notebook"],
                  split_sizes_41_43_40=log["counts_match_recollection_41_43_40"],
                  no_cell_without_features=not no_feat)
    log["strict_checks"] = checks
    # ---- cycle-1 / removal summaries
    log["rule"] = dict(drop_if_above_Ah=QD_HI, drop_if_below_Ah=QD_LO, applied_to="summary.QDischarge, struct positions 0..99 (cycles 1..100)")
    log["n_cells"] = len(cells)
    log["removal_counts_hist_all_cycles"] = {str(k): int(sum(1 for c in cells if c["n_removed"] == k)) for k in sorted(set(c["n_removed"] for c in cells))}
    log["removal_counts_hist_excl_cycle1"] = {str(k): int(sum(1 for c in cells if c["n_removed_excl_cycle1"] == k)) for k in sorted(set(c["n_removed_excl_cycle1"] for c in cells))}
    log["n_nonfinite_qd_total"] = int(sum(c["n_nonfinite_qd"] for c in cells))
    log["cells_with_moved_reference_cycle"] = [dict(cell=f"{c['batch']}#{c['orig']}", raw=c["refs_raw"], filt=c["refs_filt"]) for c in cells
                                               if c["refs_raw"] != c["refs_filt"]]
    if not all(checks.values()):
        (outdir / "loading_FAILED_checks_v2.json").write_text(json.dumps(log, indent=1, default=str))
        print("STRICT CHECK FAILED:", checks, file=sys.stderr)
        sys.exit(3)
    res = dict(seed=SEED, versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                                        sklearn=sklearn.__version__, h5py=h5py.__version__), machine=platform.machine(), loading=log)
    if sha_file and Path(sha_file).exists():
        res["files"] = json.loads(Path(sha_file).read_text())
    for key, nm in (("feat_raw", "unfiltered_rerun"), ("feat_filt", "filtered_rule")):
        for c in cells:
            c["feat"] = c[key]
        res[nm] = dict(variance_model=v1.train_eval(cells, v1.VAR_FEATS, "variance model (my reimplementation, unverified vs paper)"),
                       discharge_model=v1.train_eval(cells, v1.DIS_FEATS, "discharge model (my reimplementation, unverified vs paper)"))
    res["time_total_s"] = time.time() - t0
    (outdir / "severson_results_v2.json").write_text(json.dumps(res, indent=1, default=str))
    # ---- per-cell files
    slim = [dict(batch=c["batch"], orig=c["orig"], split=c["split"], label=c["label"], cl_file=c["cl_file"], ncyc=c["ncyc"], policy=c["policy"],
                 n_removed=c["n_removed"], n_removed_excl_cycle1=c["n_removed_excl_cycle1"], removed=c["removed"],
                 refs_raw=c["refs_raw"], refs_filt=c["refs_filt"], feat_raw=c["feat_raw"], feat_filt=c["feat_filt"],
                 qdlin_lengths=c["qdlin_lengths"]) for c in cells]
    (outdir / "severson_cells_v2.json").write_text(json.dumps(slim, indent=1))
    with open(outdir / "cycles_removed_per_cell.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["batch", "orig_index", "split", "label_cycle_life", "n_removed_cycles_1_to_100", "n_removed_excluding_cycle1", "removed_cycle:QDischarge"])
        for c in cells:
            w.writerow([c["batch"], c["orig"], c["split"], c["label"], c["n_removed"], c["n_removed_excl_cycle1"],
                        ";".join(f"{r['cycle']:.0f}:{r['QDischarge']:.4f}" for r in c["removed"])])
    (outdir / "qd_cycles1to100_all_cells.json").write_text(json.dumps({f"{c['batch']}#{c['orig']}": c["qd100"] for c in cells}))
    (outdir / "cycle1_inspection.json").write_text(json.dumps({f"{c['batch']}#{c['orig']}": c["struct_first3"] for c in cells}, indent=1))
    for (bt, og) in GLITCH_CELLS:
        c = next(c for c in cells if c["batch"] == bt and c["orig"] == og)
        rem = {r["position"] for r in c["removed"]}
        with open(outdir / f"glitch_{bt}c{og}_cycles1to100.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["position0", "summary_cycle", "QDischarge_Ah", "QCharge_Ah", "IR_ohm", "Tavg_C", "chargetime_min", "Qdlin_max_Ah", "Qdlin_nonfinite_points", "removed_by_rule"])
            for p in range(N_EARLY):
                w.writerow([p, c["sm100"]["cycle"][p], c["qd100"][p], c["sm100"]["QCharge"][p], c["sm100"]["IR"][p], c["sm100"]["Tavg"][p],
                            c["sm100"]["chargetime"][p], c["qdlin_max100"][p], c["qdlin_nonfinite100"][p], int(p in rem)])
    print("removal hist (all cycles):", log["removal_counts_hist_all_cycles"], " excl. cycle 1:", log["removal_counts_hist_excl_cycle1"])
    print("cells with moved reference cycle:", len(log["cells_with_moved_reference_cycle"]), " nonfinite QD:", log["n_nonfinite_qd_total"])
    for nm in ("unfiltered_rerun", "filtered_rule"):
        for m in ("variance_model", "discharge_model"):
            r = res[nm][m]
            print(nm, m, "n_usable", r["n_usable"], "alpha", r["alpha"], "l1", r["l1_ratio"])
            for s in ("train", "test", "secondary"):
                print("   ", s, r["metrics"][s])
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], a[3], sha_file=(a[4] if len(a) > 4 else None))
