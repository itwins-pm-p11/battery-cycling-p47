"""Diagnostics for WHERE the DFN/Chen2020 vs measured offset comes from.
Not part of the pass/fail check.  Compares the model with the Zenodo validation data at
C/10, C/2 and 1C, and checks how sensitive the 1C model is to temperature.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pybamm

HERE = Path(__file__).parent
VAL = HERE / "data" / "chen2020_validation"
OUT = HERE / "results"


def model_curve(crate, T_C=25.0, options=None):
    pv = pybamm.ParameterValues("Chen2020")
    pv["Ambient temperature [K]"] = 273.15 + T_C
    pv["Initial temperature [K]"] = 273.15 + T_C
    m = pybamm.lithium_ion.DFN(options) if options else pybamm.lithium_ion.DFN()
    exp = pybamm.Experiment([f"Discharge at {crate} C until 2.5 V"], period="10 seconds")
    sol = pybamm.Simulation(m, parameter_values=pv, experiment=exp).solve(initial_soc=1.0)
    return sol["Discharge capacity [A.h]"].entries, sol["Voltage [V]"].entries


def measured(cell, amps):
    df = pd.read_csv(VAL / f"LGM50_cell{cell}.csv", skiprows=13)
    g = df[(df["Md"] == "D") & ((df["Current [A]"] - amps).abs() < 0.05) & (df["Capacity [Ah]"].abs() > 0.2)]
    g = g[g["Cycle C"] == g["Cycle C"].mode()[0]]
    return g["Capacity [Ah]"].abs().values, g["Voltage [V]"].values, g["Temperature Cell [degC]"].mean()


def diff(q_m, v_m, q_e, v_e):
    q = np.linspace(0.05, min(q_m.max(), q_e.max()), 400)
    d = np.interp(q, q_m, v_m) - np.interp(q, q_e, v_e)
    return dict(rmse_mV=1e3 * float(np.sqrt(np.mean(d ** 2))), mean_mV=1e3 * float(d.mean()),
                max_abs_mV=1e3 * float(np.abs(d).max()))


out = {}
for lab, c, amps in [("C/10", 0.1, 0.5), ("C/2", 0.5, 2.5), ("1C", 1.0, 5.0)]:
    qm, vm = model_curve(c)
    qe, ve, Tc = measured("02", amps)
    out[f"{lab}_25C_isothermal_vs_cell02"] = dict(**diff(qm, vm, qe, ve), Q_model=float(qm.max()), Q_meas=float(qe.max()),
                                                  Tcell_mean_meas_C=float(Tc))
    print(lab, out[f"{lab}_25C_isothermal_vs_cell02"])

# temperature sensitivity of the model itself at 1C (isothermal runs)
qe, ve, _ = measured("02", 5.0)
for T in [25.0, 27.3, 38.0]:
    qm, vm = model_curve(1.0, T)
    out[f"1C_model_isothermal_{T:g}C_vs_cell02"] = dict(**diff(qm, vm, qe, ve), Q_model=float(qm.max()))
    print("1C model isothermal", T, out[f"1C_model_isothermal_{T:g}C_vs_cell02"])

# voltage at 50 % of discharged capacity, a simple number to see the offset
qm, vm = model_curve(1.0)
for name, (q, v) in {"model": (qm, vm), "cell02": measured("02", 5.0)[:2]}.items():
    out[f"V_at_half_capacity_1C_{name}"] = float(np.interp(0.5 * q.max(), q, v))
(OUT / "dfn_diagnostics.json").write_text(json.dumps(out, indent=2))
print(json.dumps({k: v for k, v in out.items() if k.startswith("V_at")}, indent=2))
