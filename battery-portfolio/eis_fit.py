"""Equivalent-circuit fit of a public Li-ion EIS spectrum.

Dataset : "EIS data of 54 21700 cells", Zenodo 10.5281/zenodo.15422339 (CC-BY-4.0)
          NMC811 21700 cylindrical cells, 30 % SoC, Keysight SL1007A, galvanostatic.
Model   : L + R0 + (R1 || CPE1) + (R2 || CPE2) + Warburg (semi-infinite)
Fit     : complex least squares, residuals weighted by 1/|Z| (relative error),
          parameters fitted in log-space so they stay positive.
Errors  : 1-sigma from the Jacobian at the optimum, covariance scaled by the
          reduced chi-square (so it reflects the actual misfit, not an assumed noise).
"""
import json
import sys
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

CELL = sys.argv[1] if len(sys.argv) > 1 else "ID15"
HERE = Path(__file__).parent
DATA = HERE / "data" / f"{CELL}.csv"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
URL = f"https://zenodo.org/api/records/15422339/files/{CELL}.csv/content"

if not DATA.exists():
    DATA.parent.mkdir(exist_ok=True)
    urllib.request.urlretrieve(URL, DATA)

d = np.genfromtxt(DATA, delimiter=",", skip_header=1)
f, zr, zi = d[:, 0], d[:, 1], d[:, 2]
w = 2 * np.pi * f
Z = zr + 1j * zi  # file convention: Imag > 0 is inductive (checked at 10 kHz)

NAMES = ["L", "R0", "R1", "Q1", "n1", "R2", "Q2", "n2", "Aw"]
UNITS = ["H", "ohm", "ohm", "F s^(n-1)", "-", "ohm", "F s^(n-1)", "-", "ohm s^-1/2"]
# CPE exponents n are fitted directly (bounded 0.3..1); all other parameters in log space.
LOG = [True, True, True, True, False, True, True, False, True]


def model(p, w):
    L, R0, R1, Q1, n1, R2, Q2, n2, Aw = p
    jw = 1j * w
    z1 = R1 / (1 + R1 * Q1 * jw ** n1)
    z2 = R2 / (1 + R2 * Q2 * jw ** n2)
    zw = Aw / np.sqrt(w) * (1 - 1j)  # semi-infinite Warburg
    return jw * L + R0 + z1 + z2 + zw


def unpack(x):
    return np.array([np.exp(v) if lg else v for v, lg in zip(x, LOG)])


def resid(x):
    r = (model(unpack(x), w) - Z) / np.abs(Z)
    return np.concatenate([r.real, r.imag])


# multi-start to avoid a local minimum
rng = np.random.default_rng(0)
base = np.array([1e-7, 0.0135, 0.003, 1.0, 0.8, 0.003, 10.0, 0.8, 1e-3])
lo = np.array([np.log(1e-10), np.log(1e-4), np.log(1e-5), np.log(1e-3), 0.3, np.log(1e-5), np.log(1e-3), 0.3, np.log(1e-6)])
hi = np.array([np.log(1e-5), np.log(0.1), np.log(0.1), np.log(1e5), 1.0, np.log(0.1), np.log(1e6), 1.0, np.log(1.0)])
x0 = np.array([np.log(v) if lg else v for v, lg in zip(base, LOG)])
best = None
for k in range(60):
    xs = x0 if k == 0 else np.clip(x0 + rng.normal(0, 1.0, x0.size) * np.where(LOG, 1.5, 0.15), lo, hi)
    try:
        s = least_squares(resid, xs, bounds=(lo, hi), x_scale=1.0, max_nfev=2000)
    except Exception:
        continue
    if best is None or s.cost < best.cost:
        best = s
sol = best
p = unpack(sol.x)

# --- refit with bound-hitting parameters fixed ----------------------------
# A parameter sitting on its bound has no valid Jacobian-based standard error
# (the likelihood is cut off there).  Fix it at the bound, refit the rest, and
# report it as "fixed" rather than quoting an invalid uncertainty.
at_bound = [bool(abs(sol.x[i] - lo[i]) < 1e-6 or abs(sol.x[i] - hi[i]) < 1e-6) for i in range(len(sol.x))]
free = np.array([not b for b in at_bound])
if not free.all():
    xfix = sol.x.copy()
    def resid_free(xf):
        x = xfix.copy(); x[free] = xf
        return resid(x)
    s2_ = least_squares(resid_free, sol.x[free], bounds=(lo[free], hi[free]), max_nfev=2000)
    xfull = xfix.copy(); xfull[free] = s2_.x
    sol_cost, sol_fun, sol_jac, sol_x = s2_.cost, s2_.fun, s2_.jac, xfull
else:
    sol_cost, sol_fun, sol_jac, sol_x = sol.cost, sol.fun, sol.jac, sol.x
p = unpack(sol_x)

# --- uncertainty -----------------------------------------------------------
m, n = sol_fun.size, int(free.sum())
dof = m - n
s2 = 2 * sol_cost / dof           # reduced chi-square, relative residuals
J = sol_jac
covf = np.linalg.inv(J.T @ J) * s2
cov = np.zeros((len(p), len(p))); idx = np.where(free)[0]
cov[np.ix_(idx, idx)] = covf
se_x = np.sqrt(np.diag(cov))
se = np.array([pv * s_ if lg else s_ for pv, s_, lg in zip(p, se_x, LOG)])
se[~free] = np.nan
from scipy.stats import t as student_t
tcrit = student_t.ppf(0.975, dof)
with np.errstate(invalid="ignore", divide="ignore"):
    corr = cov / np.outer(se_x, se_x)
# uncertainty of the sum R1+R2 (log-space Jacobian: d(R)/d(logR) = R)
g = np.zeros(len(p)); g[2] = p[2]; g[5] = p[5]
se_sum = float(np.sqrt(g @ cov @ g))
sol = type("S", (), {"fun": sol_fun, "jac": sol_jac, "x": sol_x})
n = len(p)

rms_rel = np.sqrt(np.mean(sol.fun ** 2))
res = {
    "cell": CELL, "n_points": int(f.size), "freq_range_Hz": [float(f.min()), float(f.max())],
    "dof": int(dof), "rms_relative_residual": float(rms_rel),
    "cond_J": float(np.linalg.cond(J)),
    "params": {nm: {"value": float(v), "se": None if b else float(s), "ci95_halfwidth": None if b else float(tcrit * s),
                    "rel_se_pct": None if b else float(100 * s / abs(v)), "unit": u, "fixed_at_bound": b}
               for nm, v, s, u, b in zip(NAMES, p, se, UNITS, at_bound)},
    "derived": {"R1_plus_R2_ohm": float(p[2] + p[5]), "R1_plus_R2_se_ohm": se_sum},
}
# derived: effective capacitance of each RQ and time constant
for i, (R, Q, nn) in enumerate([(p[2], p[3], p[4]), (p[5], p[6], p[7])], 1):
    C = (Q * R ** (1 - nn)) ** (1 / nn)   # effective capacitance of an R||CPE
    res["derived"][f"tau{i}_s"] = float(R * C)
    res["derived"][f"Ceff{i}_F"] = float(C)
res["derived"]["R_dc_total_to_0.05Hz_ohm"] = float(model(p, 2 * np.pi * np.array([f.min()]))[0].real)

# highly correlated pairs
pairs = []
for i in range(n):
    for j in range(i + 1, n):
        if free[i] and free[j] and abs(corr[i, j]) > 0.95:
            pairs.append([NAMES[i], NAMES[j], float(corr[i, j])])
res["corr_gt_0.95"] = pairs
(OUT / f"eis_fit_{CELL}.json").write_text(json.dumps(res, indent=2))

print(f"{CELL}: {f.size} points, dof={dof}, rms relative residual = {100*rms_rel:.2f} %, cond(J)={res['cond_J']:.2e}")
print(f"{'param':5s} {'value':>12s} {'1-sigma':>12s} {'rel%':>8s}  unit")
for nm, v, s, u, b in zip(NAMES, p, se, UNITS, at_bound):
    print(f"{nm:5s} {v:12.4e} " + ("       FIXED(bound)" if b else f"{s:12.3e} {100*s/abs(v):8.1f}") + f"  {u}")
for k, v in res["derived"].items():
    print(f"  {k} = {v:.4g}")
print(f"R1+R2 = {p[2]+p[5]:.4e} +/- {se_sum:.2e} ohm")
print("pairs |corr|>0.95:", pairs)

# --- plots -----------------------------------------------------------------
fg = np.logspace(np.log10(f.min()), np.log10(f.max()), 400)
Zf = model(p, 2 * np.pi * fg)
Zd = model(p, w)
fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
a = ax[0]
a.plot(zr * 1e3, -zi * 1e3, "o", ms=5, mfc="none", color="C0", label="data")
a.plot(Zf.real * 1e3, -Zf.imag * 1e3, "-", color="C3", label="fit")
a.set_xlabel("Z' (mOhm)"); a.set_ylabel("-Z'' (mOhm)"); a.set_aspect("equal", "datalim")
a.set_title(f"Nyquist, {CELL} (NMC811 21700, 30 % SoC)"); a.grid(alpha=.3); a.legend()
for fl in [1e4, 1e3, 1e2, 1e1, 1, 0.1]:
    i = np.argmin(abs(f - fl))
    a.annotate(f"{fl:g} Hz", (zr[i] * 1e3, -zi[i] * 1e3), textcoords="offset points", xytext=(4, 6), fontsize=7)
a = ax[1]
a.semilogx(f, zr * 1e3, "o", mfc="none", color="C0", label="data Re")
a.semilogx(fg, Zf.real * 1e3, "-", color="C3", label="fit Re")
a.semilogx(f, -zi * 1e3, "s", mfc="none", color="C2", label="data -Im")
a.semilogx(fg, -Zf.imag * 1e3, "-", color="C1", label="fit -Im")
a.set_xlabel("frequency (Hz)"); a.set_ylabel("mOhm"); a.grid(alpha=.3, which="both"); a.legend(); a.set_title("Bode components")
a = ax[2]
dr = (Zd.real - zr) / np.abs(Z) * 100; di = (Zd.imag - zi) / np.abs(Z) * 100
a.semilogx(f, dr, "o-", label="Re residual"); a.semilogx(f, di, "s-", label="Im residual")
a.axhline(0, color="k", lw=.5); a.set_xlabel("frequency (Hz)"); a.set_ylabel("(fit - data)/|Z|  (%)")
a.set_title("Residuals"); a.grid(alpha=.3, which="both"); a.legend()
fig.tight_layout()
fig.savefig(OUT / f"nyquist_{CELL}.png", dpi=130)
print("saved", OUT / f"nyquist_{CELL}.png")
