"""Collect results/sweep/case_*.json into one table + one plot, and compare the 1.5C cases
(25/35/45 degC) with the measured 7.5 A discharge of the Chen et al. validation cells."""
import glob, json
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent.parent
R = HERE / "results"; S = R / "sweep"
rows = [json.load(open(f)) for f in sorted(glob.glob(str(S / "case_*.json")))]
assert len(rows) == 15, len(rows)
df = pd.DataFrame([{k: v for k, v in r.items() if k not in ("Q_curve", "V_curve")} for r in rows])
tab = df[["task", "rate", "T_ambient_C", "current_A", "capacity_Ah", "mean_voltage_V_energy_over_capacity",
          "mean_voltage_V_time", "energy_Wh"]].rename(columns={
    "T_ambient_C": "T_C", "capacity_Ah": "cap_Ah", "mean_voltage_V_energy_over_capacity": "Vmean_E/Q_V",
    "mean_voltage_V_time": "Vmean_time_V", "energy_Wh": "E_Wh"})
tab.to_csv(R / "sweep_table.csv", index=False, float_format="%.5f")
print(tab.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
print("\nprocessors used:", sorted(set(df.cpu)), "| pybamm", set(df.pybamm), "| python", set(df.python))

# ---- plot: 3 panels (capacity, energy, mean voltage vs C-rate), one line per temperature
order = ["C/10", "C/2", "1C", "1.5C", "2C"]; x = [0.1, 0.5, 1, 1.5, 2]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
for T, col in zip([25, 35, 45], ["C0", "C1", "C3"]):
    d = df[df.T_ambient_C == T].set_index("rate").loc[order]
    for a, k, yl in zip(ax, ["capacity_Ah", "energy_Wh", "mean_voltage_V_energy_over_capacity"],
                        ["capacity to 2.5 V (A h)", "energy (W h)", "mean voltage = E/Q (V)"]):
        a.plot(x, d[k], "o-", color=col, label=f"{T} degC"); a.set_ylabel(yl)
for a in ax: a.set_xlabel("discharge rate (C)"); a.grid(alpha=.3)
ax[0].legend(); fig.suptitle("PyBaMM 26.12.1.0 DFN, Chen2020, isothermal, 15-case sweep (Slurm array 34597)")
fig.tight_layout(); fig.savefig(R / "sweep_summary.png", dpi=140); plt.close(fig)

# ---- 1.5C vs measurement (7.5 A discharge, Maccor cycle 5 of each validation cell)
VAL = HERE / "data" / "chen2020_validation"; meas = []
for c in ["02", "03", "04"]:
    d = pd.read_csv(VAL / f"LGM50_cell{c}.csv", skiprows=13)
    g = d[(d.Md == "D") & ((d["Current [A]"] - 7.5).abs() < 0.05)]
    assert g["Cycle C"].nunique() == 1
    meas.append(dict(cell=c, Q=g["Capacity [Ah]"].abs().values, V=g["Voltage [V]"].values,
                     Tmean=float(g["Temperature Cell [degC]"].mean()), Tmax=float(g["Temperature Cell [degC]"].max()),
                     Tstart=float(g["Temperature Cell [degC]"].iloc[0]), Tch=float(g["Temperature Chamber [degC]"].mean())))
out = {}
for T in [25, 35, 45]:
    r = [x_ for x_ in rows if x_["rate"] == "1.5C" and x_["T_ambient_C"] == T][0]
    Qm, Vm = np.array(r["Q_curve"]), np.array(r["V_curve"]); per = {}
    for m in meas:
        q = np.linspace(0.05, min(m["Q"].max(), Qm.max()), 400)
        dv = np.interp(q, Qm, Vm) - np.interp(q, m["Q"], m["V"])
        per[m["cell"]] = dict(rmse_mV=1e3 * float(np.sqrt(np.mean(dv**2))), mean_bias_mV=1e3 * float(dv.mean()),
                              max_abs_mV=1e3 * float(np.abs(dv).max()), cap_model=float(Qm.max()), cap_meas=float(m["Q"].max()))
    out[T] = per
print("\nmeasured 1.5C cell temperatures:", {m["cell"]: (round(m["Tstart"], 1), round(m["Tmean"], 1), round(m["Tmax"], 1)) for m in meas}, "chamber", round(meas[0]["Tch"], 1))
print("model-measured at 1.5C (7.5 A):")
for T, per in out.items():
    print(f"  {T} degC: " + " | ".join(f"cell {c}: rms {v['rmse_mV']:.1f} mV, bias {v['mean_bias_mV']:+.1f} mV, max {v['max_abs_mV']:.1f} mV" for c, v in per.items()))
json.dump(dict(per_temperature=out, measured_cell_temps={m["cell"]: dict(start=m["Tstart"], mean=m["Tmean"], max=m["Tmax"], chamber=m["Tch"]) for m in meas}),
          open(R / "sweep_1p5C_vs_measured.json", "w"), indent=2)

fig, a = plt.subplots(figsize=(7.5, 5.2))
for m, col in zip(meas, ["0.6", "0.45", "0.3"]): a.plot(m["Q"], m["V"], color=col, lw=1.2, label=f"measured cell {m['cell']}" )
for T, col in zip([25, 35, 45], ["C0", "C1", "C3"]):
    r = [x_ for x_ in rows if x_["rate"] == "1.5C" and x_["T_ambient_C"] == T][0]
    a.plot(r["Q_curve"], r["V_curve"], color=col, lw=2, label=f"DFN {T} degC isothermal")
a.set_xlabel("Discharged capacity (A h)"); a.set_ylabel("Terminal voltage (V)"); a.grid(alpha=.3); a.legend(fontsize=8)
a.set_title("1.5C (7.5 A): measured vs DFN at 25/35/45 degC")
fig.tight_layout(); fig.savefig(R / "sweep_1p5C_vs_measured.png", dpi=140)
