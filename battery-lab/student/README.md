# Coin-cell cycling lab

**The data in this lab are synthetic.** A script generated them. No cell was ever measured, and the numbers must not be quoted as results.

You get a cycling file in the style of a battery-tester export, with four coin cells (`LFP-01` to `LFP-04`). You turn it into
specific capacity (mAh/g), coulombic efficiency per cycle and rate capability, and you decide which cell is bad with a rule you can state.

## What is in this folder

| file | what it is |
|---|---|
| `README.md` | this file |
| `HANDOUT.md` | the questions you answer |
| `lab_battery_cycling.ipynb` | the analysis notebook (it has no stored outputs: you create them by running it) |
| `data/synthetic_coin_cells.csv` | the synthetic cycling file |
| `requirements.txt` | the Python packages the notebook needs |

## About the file format (read this before you use real data)

The file is a **CSV in the layout of a Maccor-style export**: a block of `key,value` header lines, one empty row, then one long table
with one row per recorded point (`Rec`, `Cycle C`, `Step`, `Test Time [s]`, `Step Time [s]`, `Capacity [Ah]`, `Energy [Wh]`, `Current [A]`,
`Voltage [V]`, `Md`). It was chosen because plain CSV opens in anything, and because that layout was copied from a real
Maccor-style CSV from a published data set. It is **not** a real Maccor file. Differences from a real export: a `Channel` column so that four cells
share one file, a per-channel `Active mass [mg]` header line, no constant-voltage hold step, and no temperature columns. A file from your own tester
will have different header keys and column names, so expect to adapt the reading code.

## Before you start

You need Python 3 and an internet connection for the one-time install. The lab was tested **only** with Python 3.14.11 on Linux and with the exact package
versions in `requirements.txt`; other Python versions, Windows and macOS were not tested (the pinned versions may not exist for an older Python: if `pip` complains, remove the `==...` pins and try again).
The environment needs about 500 MB of disk (measured: 492 MB). The notebook itself runs in a few seconds.

## Steps, from a fresh copy to a finished run

Open a terminal **inside this folder** (the one that contains `lab_battery_cycling.ipynb`).

**1. Make a private Python environment and install the packages** (once).

Linux or macOS:
```
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```
Windows (PowerShell):
```
py -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

**2. Run the notebook**, either way:

* *Interactive* (recommended while you learn): `jupyter lab`, open `lab_battery_cycling.ipynb`, then Kernel > Restart Kernel and Run All Cells.
* *All at once from the terminal*:
  ```
  jupyter nbconvert --to notebook --execute --output lab_run.ipynb lab_battery_cycling.ipynb
  ```
  This writes `lab_run.ipynb` with all outputs stored. Open it with `jupyter lab`, or convert it with
  `jupyter nbconvert --to html lab_run.ipynb`.

**3. Check that it worked.** The folder `outputs/` now holds:
`cycle_table.csv`, `rate_capability_mAh_g.csv`, `rate_capability_percent_of_C10.csv`, `flag_table.csv`,
`capacity_and_CE.png` and `rate_capability.png`. The last lines of the notebook print `Flagged cell(s): [...]`.
If a cell stops with an error, read the message: the notebook checks the data on purpose and says what is wrong.

**4. Answer the questions** in `HANDOUT.md`. Keep your answers in your own file, and say where each number comes from.

## If something goes wrong (these fixes are the usual ones; they were NOT tested in this lab)

* `jupyter: command not found`: the environment is not active. Repeat the `activate` line of step 1.
* `FileNotFoundError: data/synthetic_coin_cells.csv`: the terminal is not in this folder. Run `ls data` (or `dir data`) to check.
* `ModuleNotFoundError`: run `pip install -r requirements.txt` again with the environment active.
* A `kernel` error in `nbconvert`: run `python -m ipykernel install --user --name python3` and try again.
