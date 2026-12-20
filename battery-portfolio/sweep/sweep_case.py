"""One sweep case: Chen2020 DFN at one C-rate and one ambient temperature.
Usage: sweep_case.py <task_id 0..14>   (task_id = i_temp*5 + i_rate)
Writes results/sweep/case_<id>.json (small).  Isothermal at the ambient temperature,
initial SoC = 1, discharge to 2.5 V -- same settings as dfn_chen2020.py except the temperature.
"""
import json, platform, sys, time
from pathlib import Path
import numpy as np
import pybamm

RATES = [("C/10", 0.1), ("C/2", 0.5), ("1C", 1.0), ("1.5C", 1.5), ("2C", 2.0)]
TEMPS_C = [25.0, 35.0, 45.0]
tid = int(sys.argv[1]); out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("results/sweep")
out.mkdir(parents=True, exist_ok=True)
T_C = TEMPS_C[tid // len(RATES)]; lab, c = RATES[tid % len(RATES)]

t0 = time.time()
pv = pybamm.ParameterValues("Chen2020")
pv["Ambient temperature [K]"] = 273.15 + T_C
pv["Initial temperature [K]"] = 273.15 + T_C
model = pybamm.lithium_ion.DFN()
exp = pybamm.Experiment([f"Discharge at {c} C until 2.5 V"], period="2 seconds" if c >= 1.5 else "10 seconds")
sol = pybamm.Simulation(model, parameter_values=pv, experiment=exp).solve(initial_soc=1.0)
t = sol["Time [s]"].entries; Q = sol["Discharge capacity [A.h]"].entries
V = sol["Voltage [V]"].entries; I = sol["Current [A]"].entries
E = float(np.trapezoid(V * I, t) / 3600.0)           # Wh, integral of V*I dt
res = dict(task=tid, rate=lab, c_rate=c, current_A=float(I[len(I)//2]), T_ambient_C=T_C,
           capacity_Ah=float(Q[-1]), energy_Wh=E,
           mean_voltage_V_time=float(np.trapezoid(V, t) / (t[-1] - t[0])),
           mean_voltage_V_energy_over_capacity=E / float(Q[-1]),
           V_start=float(V[0]), V_end=float(V[-1]), n_points=int(len(t)),
           # curve kept (decimated) so the collector can compare with measured data
           Q_curve=[float(x) for x in Q[::max(1, len(Q)//150)]] + [float(Q[-1])],
           V_curve=[float(x) for x in V[::max(1, len(V)//150)]] + [float(V[-1])],
           pybamm=pybamm.__version__, python=platform.python_version(), machine=platform.machine(),
           cpu=next((l.split(":")[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name")), "?"),
           host=platform.node(), wall_s=time.time() - t0)
(out / f"case_{tid:02d}.json").write_text(json.dumps(res))
print(f"task {tid}: {lab} {T_C:g}C  Q={res['capacity_Ah']:.4f} Ah  E={E:.4f} Wh  Vmean={res['mean_voltage_V_energy_over_capacity']:.4f} V  ({res['wall_s']:.1f}s on {res['host']})")
