"""Two constant-prediction baselines for the Severson runs, each named for what it is.

  geometric-mean baseline : predict 10**mean(log10(train cycle life)) for every cell  (log-space mean)
  arithmetic-mean baseline: predict mean(train cycle life) for every cell             (plain mean of the labels)

Both ignore the cell's features entirely.  Labels and splits come from run 34613's severson_cells.json and are
checked to be identical to run 34615's severson_cells_v2.json.  Error metrics are the same as in the model tables:
mean absolute percent error of cycle life, and RMSE in cycles.
Usage:  python baselines.py  (run from this folder; writes ../results/severson/baselines_named.json)
"""
import json
from pathlib import Path

import numpy as np

R = Path(__file__).resolve().parent.parent / "results" / "severson"
c1 = json.load(open(R / "results_34613" / "severson_cells.json"))
c2 = json.load(open(R / "results_v2_34615" / "severson_cells_v2.json"))
assert [(c["batch"], c["orig"], c["split"], c["label"]) for c in c1] == [(c["batch"], c["orig"], c["split"], c["label"]) for c in c2], \
    "labels/splits differ between run 34613 and run 34615"

train = np.array([c["label"] for c in c1 if c["split"] == "train"], float)
out = dict(n_train=int(train.size), source="results_34613/severson_cells.json (labels/splits identical to results_v2_34615)")
preds = {"geometric_mean_baseline_10^mean(log10 life)": float(10 ** np.mean(np.log10(train))),
         "arithmetic_mean_baseline_mean(life)": float(np.mean(train))}
for name, p in preds.items():
    out[name] = dict(prediction_cycles=p)
    for s, label in (("test", "primary_test"), ("secondary", "secondary_test")):
        y = np.array([c["label"] for c in c1 if c["split"] == s], float)
        out[name][label] = dict(n=int(y.size), mean_abs_percent_error=float(np.mean(np.abs(p - y) / y) * 100),
                                rmse_cycles=float(np.sqrt(np.mean((p - y) ** 2))))
(R / "baselines_named.json").write_text(json.dumps(out, indent=1))
for name in preds:
    o = out[name]
    print(f"{name:48s} predicts {o['prediction_cycles']:.1f} cycles | primary {o['primary_test']['mean_abs_percent_error']:.2f} % "
          f"(RMSE {o['primary_test']['rmse_cycles']:.1f}) | secondary {o['secondary_test']['mean_abs_percent_error']:.2f} % "
          f"(RMSE {o['secondary_test']['rmse_cycles']:.1f})")
