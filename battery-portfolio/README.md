# Li-ion portfolio: EIS equivalent-circuit fit + PyBaMM DFN (Chen2020)

Rerun everything: `./run_all.sh` (about 1 min; needs network for pip and two Zenodo downloads).
Tested with Python 3.14.11. Pinned packages are in `requirements.txt` (and `requirements-severson.txt` for `severson/`). The downloaded data go to `data/`, which is not committed.

| file | what it does |
|---|---|
| `eis_fit.py <ID>` | fits the equivalent circuit to one cell's spectrum, writes `results/eis_fit_<ID>.json` and `results/nyquist_<ID>.png` |
| `dfn_chen2020.py` | DFN + Chen2020 at C/10, C/2, 1C, 2C, 25 degC; 1C check against measurements; writes `results/dfn_*.png/json` |
| `dfn_diagnostics.py` | extra runs that probe where the 1C offset comes from (not part of the pass/fail check) |

---------------------------------------------------------------------------

## 1. EIS fit

**Dataset.** "EIS data of 54 21700 cells", M. Moertelmaier, M. Kasper, S. Clark.
Zenodo, published 2025-05-26. DOI 10.5281/zenodo.15422339, https://zenodo.org/records/15422339.
**License: CC-BY-4.0** (the record's license). The record's table-schema JSON file names Apache-2.0
for that schema file only; the data are CC-BY-4.0.
Per the record description: NMC811 21700 cylindrical cells, 30 % SoC, Keysight SL1007A, galvanostatic.
Each file has 44 points, 0.05 Hz to 10 kHz. I fitted ID15 (main result) and ID01, ID20, ID40 as a repeat check.
I did not find the measurement temperature in the part of the record I read, so none is stated here.

**Model.** `L + R0 + (R1 || CPE1) + (R2 || CPE2) + Warburg`, semi-infinite Warburg `Z = Aw (1 - j) / sqrt(w)`.
CPE: `Z = 1 / (Q (jw)^n)`. Complex least squares, residuals weighted by 1/|Z|, 60 random starts, bounded.
Uncertainty is the 1-sigma from the Jacobian, with the covariance scaled by the reduced chi-square (80 degrees of freedom).

**Result, cell ID15** (rms relative residual 0.60 %).

| parameter | value | 1-sigma | unit |
|---|---|---|---|
| L | 93.0 | 0.9 | nH |
| R0 | 13.631 | 0.033 | mOhm |
| R1 | 2.393 | 0.324 | mOhm |
| Q1 | 0.1308 | 0.0102 | F (n1 = 1) |
| n1 | 1 | not estimated (fixed at its upper bound) | - |
| R2 | 2.294 | 0.350 | mOhm |
| Q2 | 0.968 | 0.182 | F s^(n2-1) |
| n2 | 0.960 | 0.053 | - |
| Aw | 1.056 | 0.031 | mOhm s^-1/2 |
| R1 + R2 | 4.688 | 0.050 | mOhm |

![Nyquist, data vs fit, ID15](results/nyquist_ID15.png)

**Limits you should state if asked.**
- **n1 hit its upper bound (1.0).** The data do not support a CPE for the first arc, so it behaves as an ideal capacitor.
  I fixed n1 = 1 and refitted the others. Their uncertainties are therefore conditional on n1 = 1, and n1 has no uncertainty.
- **R1 and R2 are strongly anti-correlated (-0.99).** The two arcs overlap (time constants about 0.3 ms and 1.7 ms).
  Individually each is only known to about 14 to 15 %, but their sum is known to about 1 %.
  With 44 points and 9 free parameters this circuit is at the edge of what the data can resolve.
- **The residuals are not random.** They reach 1 % at 1 to 3 kHz and 3.4 % at the 10 kHz point (see the right panel of
  `results/nyquist_ID15.png`). The quoted sigmas assume independent residuals, so they are probably too small.
  They are statistical only: no instrument or cell-to-cell error is included.
- **Repeat cells (same fit):** R0 = 13.45 to 13.83 mOhm and R1 + R2 = 3.85 to 4.69 mOhm across ID01, ID15, ID20, ID40.
  ID15 has the largest R1 + R2.

---------------------------------------------------------------------------

## 2. PyBaMM DFN, Chen2020

- **PyBaMM 26.12.1.0**, `pybamm.lithium_ion.DFN()`, parameter set **`Chen2020`** (LG M50, 5 Ah, 2.5 to 4.2 V).
- Parameter values: I changed none. I only asserted in code that ambient and initial temperature = 298.15 K (25 degC),
  cut-off = 2.5 V and nominal capacity = 5 Ah.

**Settings changed from the defaults (everything else is default):**
1. `initial_soc=1.0`, i.e. start fully charged.
2. `pybamm.Experiment(["Discharge at <rate> C until 2.5 V"])` instead of the default 1 h discharge.
3. Output `period` of 10 s (2 s at 2C). This changes only how many points are stored.

Not changed: model options (thermal stays `isothermal`), mesh, solver and tolerances.
PyBaMM prints a warning that the "heat of mixing" option now defaults to true. I did not set it and did not test its effect;
it concerns the heat source, so I expect it to matter only for the lumped-thermal diagnostic below.

![DFN discharge, four rates](results/dfn_discharge_curves.png)

Discharged capacity to 2.5 V: C/10 5.134 Ah, C/2 5.069 Ah, 1C 4.992 Ah, 2C 4.784 Ah.

### 1C check against the published measurement

- **Reference.** This is not a digitised figure. It is the measured validation data of the parameter set's paper:
  Chen, Brosa Planella, O'Regan, Gastol, Widanage, Kendrick, J. Electrochem. Soc. 167, 080534 (2020),
  doi 10.1149/1945-7111/ab9050. The data are Zenodo 10.5281/zenodo.4032561 (CC-BY-4.0), three LG M50 cells, the 5 A discharge.
  I could not open the paper itself (the publisher returned HTTP 403). So I do not know what model-vs-data agreement the paper reported.
  This check says nothing about whether PyBaMM matches the paper's own simulation.
- **Tolerance.** I set it before looking at any comparison. It is my choice, not taken from the paper:
  RMS voltage error <= 30 mV, max error <= 100 mV, discharged capacity within 5 %.
  The error is evaluated over 0.05 Ah to the end of the shorter curve, skipping the initial transient.
- **Outcome: FAIL on voltage, pass on capacity.**

| | cell 02 | cell 03 | cell 04 | tolerance |
|---|---|---|---|---|
| RMS error | 59.2 mV | 53.0 mV | 51.4 mV | 30 mV |
| max error | 167.6 mV | 156.2 mV | 164.4 mV | 100 mV |
| mean bias (model - measured) | +54.9 mV | +48.0 mV | +46.5 mV | - |
| capacity error | +1.26 % | +1.15 % | +1.23 % | 5 % |

Model capacity is 4.992 Ah; measured is 4.930 Ah (4.925 to 4.935 across the three cells).
The measured cell-to-cell spread of voltage is 19 mV, so the offset is well above the scatter between cells.

![1C model vs measured](results/dfn_1C_vs_measured.png)

### Where and why they differ

**Where.** The model voltage is higher than the measurement over the whole discharge.
- RMS error by region (cell 02): 37 mV in the first 0.5 Ah, 54 mV mid-discharge, 64 mV at 3.5 to 4.5 Ah, 92 mV in the final 0.4 Ah.
- The largest error is at the end: the measured voltage drops earlier, reaching 2.5 V at 4.93 Ah against the model's 4.99 Ah.

**What I tested, and what I could not explain.**
- The measured cells were not at 25 degC. The chamber was about 27.3 degC, and cell-surface temperature averaged 36 to 39 degC
  with peaks of 42 to 46 degC (self-heating at 5 A). So this is not a strict 25 degC comparison.
- That is not the explanation, though. Making the model warmer moves it further away:
  isothermal 25 degC gives 59.6 mV RMS vs cell 02, 27.3 degC gives 64.2 mV, 38 degC gives 83.6 mV.
  The lumped-thermal DFN gives 88.5 mV RMS (maximum cell temperature 47.4 degC).
- The offset is not specific to 1C. Against the same cell 02, the model has a mean bias of about +67 mV at C/10 and C/2
  and +56 mV at 1C. Its capacity is +2.7 % high at C/10 (5.134 Ah vs 4.998 Ah) and +2.9 % high at C/2 (5.069 Ah vs 4.924 Ah).
  A bias that does not shrink at C/10 points to something other than rate-dependent kinetics.
  My untested hypotheses are the open-circuit-voltage curves or stoichiometry window of the set,
  or a difference between this PyBaMM version and the one the set was validated with.
  I did not run anything to separate these, so the cause is **not established**.
- The 2C curve has no measured counterpart, because the paper's data set has 1.5C but no 2C.

---------------------------------------------------------------------------

## 3. Slurm sweep: C-rate x ambient temperature (15 cases)

Slurm array job **34597** on `cpu-spot`, one task per case (`sweep/sweep_case.py`, `sweep/sweep.sbatch`), `--time=00:15:00` per task
(set by me, not announced before submission). Same model and settings as section 2 except the ambient/initial temperature (25, 35, 45 degC, isothermal).
Environment on the nodes: Python 3.12.16 (nodes ship 3.9, so I installed 3.12 with uv) and PyBaMM 26.12.1.0.
Setup jobs: 34595 (FAILED, my script bug) and 34596 (COMPLETED).
Tasks 0 and 1 ran on cpu-spot-3, and tasks 2 to 14 on other nodes. Processors used: AMD EPYC 7R13 and Intel Xeon 8488C.
All 15 tasks ended COMPLETED with one attempt each (`sacct -D` shows one row per task, no NODE_FAIL). **No spot task was requeued.**
Rerun: the cluster step is not in `run_all.sh`; submit `sweep/setup_env*.sbatch` then `sweep/sweep.sbatch` from the cluster home, copy `results/case_*.json` to `results/sweep/`, then `python sweep/collect.py`.

Table: `results/sweep_table.csv` (capacity to 2.5 V, mean voltage = E/Q, energy). Plot: `results/sweep_summary.png`.
Over 25 to 45 degC the model's capacity rises by 0.07 to 0.5 % depending on rate, and the mean voltage by 0.007 to 0.04 V; exact values are in the CSV.

### Does 35 degC close the 1.5C voltage gap? No: it widens it.
Measured reference: the 7.5 A discharge in the same Zenodo set (10.5281/zenodo.4032561).
Model minus measured, RMS over 0.05 Ah to the end of the shorter curve (three cells):

| model temperature | RMS (mV) | mean bias (mV) |
|---|---|---|
| 25 degC | 29.9 to 40.2 | +20.7 to +33.5 |
| 35 degC | 47.7 to 59.7 | +42.8 to +55.5 |
| 45 degC | 64.9 to 77.3 | +61.6 to +74.4 |

- The 38 degC figure is the **1C** mean cell temperature. At 1.5C the measured cell surface averaged 43.8 to 47.6 degC and peaked at 52 to 58 degC, starting from about 26.5 degC. So 35 degC is not the right temperature for this rate either.
- A warmer isothermal model raises the model voltage, and the model is already above the data. So the temperature sensitivity of the parameter set does not explain the gap, as at 1C.
- This 1.5C comparison was not covered by the tolerance I set for 1C, so I do not give it a pass/fail verdict.

## 4. Early cycle-life prediction, Severson et al. 2019 LFP/graphite fast-charge data

Data: the three MATLAB v7.3 batch files from data.matr.io (2017-05-12, 2017-06-30, 2018-04-12; 8,269,341,808 bytes in total;
the licence, CC BY 4.0, is as read from the project page in a browser by the repository owner; I could not fetch that page programmatically). SHA-256 values are in
`results/severson/results_v2_34615/file_sha256.json`. Slurm jobs (cpu-spot, 2 h limit, raw files only in node scratch and deleted at the end):
**34613** (original run) and **34615** (re-run with the cleaning rule below, plus an unfiltered re-run that reproduces 34613 to 2e-15 relative).
Code: `severson/` (`severson_pipeline.py` = run 34613, `severson_pipeline_v2.py` = run 34615).

**What is and is not verified.** The authors' data-loading and cleaning code is public and was followed (cell counts: 41 train / 43 primary test / 40 secondary test).
Their modelling code is under an academic licence, so the variance and discharge models here are **my reimplementation, with features from my recollection of the paper**.
The paper's own error definitions and Table 1 baseline numbers could not be read (bot checks on every open copy), so **the baseline from the paper is unverified and no numbers are quoted from it**.
The held-out chemistry (Sandia NMC/NCA) is **left out**: no downloadable file or cycle-life labels could be confirmed.

**Cycle-1 finding.** In all 41 batch-1 cells, cycle 1 is a two-point all-zero placeholder (zero capacity, resistance and temperature). Batches 2 and 3 have real cycle-1 data. The features start at cycle 2, so run 34613 is not affected.

**Cleaning rule (fixed before run 34615, applied to all 124 cells before any feature was computed):** drop any cycle in 1 to 100 whose discharge capacity is above 1.2 Ah or below 0.5 Ah, then recompute the features.
It removed the cycle-1 placeholder in 41 cells and, apart from that, 2 cycles: `b1#0` cycle 12 (1.539 Ah) and `b1#18` cycle 40 (2.884 Ah). The rule was written after the two outliers had been seen in run 34613, so the filtered primary-test number is not an independent test score.
Per-cell counts: `results/severson/results_v2_34615/cycles_removed_per_cell.csv`.

Errors on cycle life (mean absolute percent error; RMSE in cycles in brackets). Models are fitted on log10(cycle life).

| model | primary test (43) 34613 | primary test (43) 34615, rule applied | secondary test (40), both runs |
|---|---|---|---|
| variance model (1 feature) | 14.75 % (138.0) | 14.75 % (138.0) | 11.41 % (196.0) |
| discharge model (6 features) | 16.38 % (310.1) | 12.66 % (102.1) | 10.96 % (169.8) |
| baseline: geometric mean, predicts 10^mean(log10 train life) = 622.3 cycles | 35.00 % (400.7) | same | 36.05 % (510.6) |
| baseline: arithmetic mean, predicts mean(train life) = 673.8 cycles | 39.46 % (392.8) | same | 31.23 % (470.3) |

The two baselines are constant predictions that ignore the features. An earlier draft of this table labelled the geometric-mean baseline "predict the training mean"; that label was wrong (the plain mean of the labels gives 39.5 % and 31.2 %), and it was corrected here.
The key `trivial_baseline_predict_train_mean_log10` inside the result JSON files already means the geometric one. Both baselines are recomputed by `severson/baselines.py` into `results/severson/baselines_named.json`.
The original 34613 files are unchanged.

---------------------------------------------------------------------------

## Headline numbers
- EIS ID15: R0 = 13.631 mOhm (+/- 0.033), R1 + R2 = 4.688 mOhm (+/- 0.050).
- DFN 1C vs measurement: RMS 51 to 59 mV (tolerance 30 mV), max 156 to 168 mV (tolerance 100 mV), capacity +1.2 % (tolerance 5 %).
