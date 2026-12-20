"""PyBaMM DFN, Chen2020 parameter set (LG M50, NMC811/graphite-SiOx, 5 Ah), 25 degC.

Discharge at C/10, C/2, 1C, 2C from a fully charged state (initial SoC = 1) to the
2.5 V cut-off, plotted as voltage vs discharged capacity.  The 1C curve is then
checked against the measured validation data published with the parameter set's
paper (Chen et al., J. Electrochem. Soc. 167, 080534 (2020); data: Zenodo
10.5281/zenodo.4032561, CC-BY-4.0).

Settings that differ from PyBaMM defaults: see SETTINGS_CHANGED below (also written
to results/dfn_settings.json).  Everything else is the PyBaMM default.
"""
import json
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pybamm

HERE = Path(__file__).parent
OUT = HERE / "results"; OUT.mkdir(exist_ok=True)
VAL = HERE / "data" / "chen2020_validation"; VAL.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------------------------------
# PASS/FAIL TOLERANCE FOR THE 1C CHECK -- fixed BEFORE the comparison was run.
# These are my engineering choices, not values taken from the paper.
TOL_RMSE_V = 0.030      # RMS voltage error over the common capacity range (V)
TOL_MAX_V = 0.100       # max |voltage error| over the common capacity range (V)
TOL_CAP_REL = 0.05      # relative error in total discharged capacity to 2.5 V
# --------------------------------------------------------------------------

CAP_NOM = 5.0           # Ah, "Nominal cell capacity [A.h]" in Chen2020
C_RATES = {"C/10": 0.1, "C/2": 0.5, "1C": 1.0, "2C": 2.0}
T_AMB_C = 25.0

SETTINGS_CHANGED = {
    "model": "pybamm.lithium_ion.DFN() with default options (unchanged)",
    "parameter_set": "Chen2020 (pybamm.ParameterValues('Chen2020'))",
    "changed_from_default": [
        "Initial state of charge: sim.solve(initial_soc=1.0) i.e. start fully charged "
        "(PyBaMM default initial concentrations are not used)",
        "Drive cycle: pybamm.Experiment(['Discharge at <rate> until 2.5 V']) instead of the "
        "default 1 h 1C discharge; 2.5 V = Chen2020 'Lower voltage cut-off [V]' (not edited)",
        "Output sampling: period='10 seconds' for C/10 .. 1C and '2 seconds' for 2C "
        "(only affects how many points are stored; solver tolerances are unchanged)",
    ],
    "NOT changed (checked in code)": [
        "Thermal option stays 'isothermal'; 'Ambient temperature [K]' = 298.15 already equals 25 degC in Chen2020",
        "Mesh / var_pts, solver (CasadiSolver default), tolerances, SEI/plating/lithium-plating options: all default",
    ],
}


def run(rate_label, crate, parameter_values, options=None):
    model = pybamm.lithium_ion.DFN(options) if options else pybamm.lithium_ion.DFN()
    period = "2 seconds" if crate >= 2 else "10 seconds"
    exp = pybamm.Experiment([f"Discharge at {crate} C until 2.5 V"], period=period)
    sim = pybamm.Simulation(model, parameter_values=parameter_values, experiment=exp)
    sol = sim.solve(initial_soc=1.0)
    t = sol["Time [s]"].entries
    return dict(
        t=t,
        Q=sol["Discharge capacity [A.h]"].entries,
        V=sol["Voltage [V]"].entries,
        I=sol["Current [A]"].entries,
        T=sol["Volume-averaged cell temperature [C]"].entries,
        sol=sol,
    )


def main():
    pv = pybamm.ParameterValues("Chen2020")
    # --- verify the claims in SETTINGS_CHANGED rather than assuming them ---
    assert abs(pv["Ambient temperature [K]"] - (273.15 + T_AMB_C)) < 1e-9
    assert abs(pv["Initial temperature [K]"] - (273.15 + T_AMB_C)) < 1e-9
    assert pv["Lower voltage cut-off [V]"] == 2.5
    assert pv["Nominal cell capacity [A.h]"] == CAP_NOM
    print("PyBaMM", pybamm.__version__)
    print("default DFN thermal option:", pybamm.lithium_ion.DFN().options["thermal"])

    res = {}
    for lab, c in C_RATES.items():
        res[lab] = run(lab, c, pv)
        r = res[lab]
        print(f"{lab:5s} I={r['I'][len(r['I'])//2]:.3f} A  Q_dis={r['Q'][-1]:.4f} Ah  "
              f"V0={r['V'][0]:.4f} V  Vend={r['V'][-1]:.4f} V  npts={len(r['t'])}")

    # ---------------- plot 1: four rates -----------------
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    for (lab, r), col in zip(res.items(), ["C0", "C1", "C2", "C3"]):
        ax.plot(r["Q"], r["V"], color=col, label=f"{lab}  (Q = {r['Q'][-1]:.3f} Ah)")
    ax.set_xlabel("Discharged capacity (A h)"); ax.set_ylabel("Terminal voltage (V)")
    ax.set_title(f"PyBaMM {pybamm.__version__} DFN, Chen2020, {T_AMB_C:.0f} degC isothermal")
    ax.grid(alpha=.3); ax.legend()
    fig.tight_layout(); fig.savefig(OUT / "dfn_discharge_curves.png", dpi=140); plt.close(fig)

    # ---------------- reference data: Chen et al. validation set ----------------
    exps = []
    for c in ["02", "03", "04"]:
        f = VAL / f"LGM50_cell{c}.csv"
        if not f.exists():
            urllib.request.urlretrieve(
                f"https://zenodo.org/api/records/4032561/files/LGM50_cell{c}.csv/content", f)
        df = pd.read_csv(f, skiprows=13)
        # the 1C discharge: Maccor cycle 4 (current = 5.000 A, mode 'D')
        g = df[(df["Md"] == "D") & ((df["Current [A]"] - CAP_NOM).abs() < 0.05)]
        assert g["Cycle C"].nunique() == 1, "expected exactly one 1C discharge step"
        exps.append(dict(cell=c, Q=g["Capacity [Ah]"].abs().values, V=g["Voltage [V]"].values,
                         Tcell=g["Temperature Cell [degC]"].values,
                         Tch=g["Temperature Chamber [degC]"].values))

    m = res["1C"]
    stats = {}
    for e in exps:
        qmax = min(e["Q"].max(), m["Q"].max())
        q = np.linspace(0.05, qmax, 400)  # skip first 0.05 Ah (instantaneous IR-drop transient)
        ve = np.interp(q, e["Q"], e["V"]); vm = np.interp(q, m["Q"], m["V"])
        d = vm - ve
        stats[e["cell"]] = dict(
            rmse_V=float(np.sqrt(np.mean(d ** 2))), max_abs_V=float(np.abs(d).max()),
            mean_bias_V=float(d.mean()), q_at_max_err_Ah=float(q[np.abs(d).argmax()]),
            cap_exp_Ah=float(e["Q"].max()), cap_model_Ah=float(m["Q"].max()),
            cap_rel_err=float((m["Q"].max() - e["Q"].max()) / e["Q"].max()),
            Tcell_mean_C=float(e["Tcell"].mean()), Tcell_max_C=float(e["Tcell"].max()),
            Tchamber_mean_C=float(e["Tch"].mean()),
            v_err_by_region={f"{a:.1f}-{b:.1f} Ah": float(np.sqrt(np.mean(d[(q >= a) & (q < b)] ** 2)))
                             for a, b in [(0.05, 0.5), (0.5, 3.5), (3.5, 4.5), (4.5, 6)] if ((q >= a) & (q < b)).any()},
        )

    # cell-to-cell spread of the experiments themselves
    qq = np.linspace(0.05, min(e["Q"].max() for e in exps), 400)
    Ve = np.array([np.interp(qq, e["Q"], e["V"]) for e in exps])
    spread = float((Ve.max(0) - Ve.min(0)).max())

    # ---------- diagnostic (NOT the headline result): same model with a lumped thermal model ----------
    # Chen2020 'Total heat transfer coefficient' etc. are the set's own values; only the thermal option changes.
    th = run("1C", 1.0, pybamm.ParameterValues("Chen2020"), options={"thermal": "lumped"})
    qmax = min(exps[0]["Q"].max(), th["Q"].max()); q = np.linspace(0.05, qmax, 400)
    d_th = np.interp(q, th["Q"], th["V"]) - np.interp(q, exps[0]["Q"], exps[0]["V"])
    thermal_diag = dict(rmse_V_vs_cell02=float(np.sqrt(np.mean(d_th ** 2))),
                        max_abs_V_vs_cell02=float(np.abs(d_th).max()),
                        model_Tmax_C=float(th["T"].max()), cap_Ah=float(th["Q"].max()))

    # ---------------- plot 2: 1C vs experiment ----------------
    fig, ax = plt.subplots(2, 1, figsize=(7.5, 7.5), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.4]))
    for e, col in zip(exps, ["0.55", "0.4", "0.25"]):
        ax[0].plot(e["Q"], e["V"], color=col, lw=1.2, label=f"measured, LG M50 cell {e['cell']} (Chen 2020 / Zenodo)")
    ax[0].plot(m["Q"], m["V"], "C3", lw=2, label="DFN Chen2020, 25 degC isothermal")
    ax[0].plot(th["Q"], th["V"], "C0--", lw=1.4, label="diagnostic: DFN with lumped thermal model")
    ax[0].set_ylabel("Terminal voltage (V)"); ax[0].grid(alpha=.3); ax[0].legend(fontsize=8)
    ax[0].set_title("1C discharge (5 A): model vs published measurement")
    for e, col in zip(exps, ["0.55", "0.4", "0.25"]):
        qmax = min(e["Q"].max(), m["Q"].max()); q = np.linspace(0.05, qmax, 400)
        ax[1].plot(q, 1e3 * (np.interp(q, m["Q"], m["V"]) - np.interp(q, e["Q"], e["V"])), color=col)
    ax[1].axhspan(-1e3 * TOL_MAX_V, 1e3 * TOL_MAX_V, color="g", alpha=.08, label=f"+/-{1e3*TOL_MAX_V:.0f} mV max tol.")
    ax[1].axhline(0, color="k", lw=.5)
    ax[1].set_xlabel("Discharged capacity (A h)"); ax[1].set_ylabel("model - measured (mV)")
    ax[1].grid(alpha=.3); ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(OUT / "dfn_1C_vs_measured.png", dpi=140); plt.close(fig)

    ok_rmse = all(s["rmse_V"] <= TOL_RMSE_V for s in stats.values())
    ok_max = all(s["max_abs_V"] <= TOL_MAX_V for s in stats.values())
    ok_cap = all(abs(s["cap_rel_err"]) <= TOL_CAP_REL for s in stats.values())
    summary = dict(
        pybamm_version=pybamm.__version__, parameter_set="Chen2020", model="DFN (default options)",
        temperature_C=T_AMB_C, settings=SETTINGS_CHANGED,
        capacities_Ah={k: float(v["Q"][-1]) for k, v in res.items()},
        tolerance=dict(rmse_V=TOL_RMSE_V, max_abs_V=TOL_MAX_V, cap_rel=TOL_CAP_REL),
        comparison_1C=stats, experiment_cell_to_cell_spread_V=spread,
        verdict=dict(rmse=ok_rmse, max=ok_max, capacity=ok_cap, all=bool(ok_rmse and ok_max and ok_cap)),
        thermal_diagnostic=thermal_diag,
    )
    (OUT / "dfn_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps({k: summary[k] for k in ["comparison_1C", "experiment_cell_to_cell_spread_V", "verdict", "thermal_diagnostic"]}, indent=2))


if __name__ == "__main__":
    main()
