# battery-cycling-p47

Battery analysis code, written for a portfolio: an impedance (EIS) fit, a PyBaMM DFN model checked against measured data, a 15-case Slurm sweep, an early cycle-life model on the Severson et al. data, and a small teaching lab on **synthetic** coin-cell data.

Nothing here is a claim about a cell I built or measured. All measured data are public data sets (listed below) and are **not** stored in this repository; the code downloads them.

| folder | what it is |
|---|---|
| [`battery-portfolio/`](battery-portfolio/) | EIS equivalent-circuit fit, PyBaMM DFN (Chen2020) vs measured LG M50 data, Slurm sweep, Severson early cycle-life pipeline. Its own [README](battery-portfolio/README.md) holds the results, limits and caveats. |
| [`battery-lab/`](battery-lab/) | A hands-on lab on a **synthetic** coin-cell cycling file: student notebook, handout and the data file. The instructor solution and generator are kept privately and are not in this repository. |

## Public data sets used

| use | data set | licence | link |
|---|---|---|---|
| EIS fit | "EIS data of 54 21700 cells", Moertelmaier, Kasper, Clark (Zenodo, 2025) | CC-BY-4.0 (as stated on the record) | https://zenodo.org/records/15422339 (doi 10.5281/zenodo.15422339) |
| DFN validation and sweep comparison | LG M50 validation data of Chen et al., J. Electrochem. Soc. 167, 080534 (2020) | CC-BY-4.0 (as stated on the record) | https://zenodo.org/records/4032561 (doi 10.5281/zenodo.4032561) |
| Severson cycle-life pipeline | Severson et al., Nature Energy 4, 383 (2019), 124 LFP/graphite cells, three batch files (8.27 GB), from data.matr.io | CC BY 4.0, as read from the project page in a browser by the repository owner; I could not fetch that page programmatically, so check it yourself before reuse | paper: https://doi.org/10.1038/s41560-019-0356-8 ; download endpoint used by the scripts: `https://data.matr.io/1/api/v1/file/<id>/download` (ids are in `severson/run_severson_v2.sbatch`) |
| PyBaMM parameters | `Chen2020` parameter set shipped with PyBaMM 26.12.1.0 | see the PyBaMM licence | https://pybamm.org |

The lab data in `battery-lab/student/data/synthetic_coin_cells.csv` is **synthetic**: a script generated it and no cell was measured. It is included in the repository.

## How to rerun each part

Python 3 and network access are needed. Everything was tested only on **Python 3.14.11 on Linux** (except the cluster steps, which used Python 3.12); Windows and macOS were not tested.

### 1. EIS fit, DFN check, diagnostics (about 1 minute)
```
cd battery-portfolio
./run_all.sh
```
This creates `.venv`, installs `requirements.txt`, downloads the four EIS files and three LG M50 files into `data/` (not committed), and rewrites `results/`. Checked from a fresh copy of this repository's `battery-portfolio/`: it finished with exit 0 in 52 s.

### 2. Sweep summary (the cluster step is not included in `run_all.sh`)
The 15 PyBaMM cases were run as a Slurm array (`sweep/sweep.sbatch`, with `sweep/setup_env*.sbatch` for the environment). Their per-case outputs are committed in `results/sweep/`, so the summary table and plot can be rebuilt without a cluster, after step 1 has downloaded the measured data:
```
cd battery-portfolio
.venv/bin/python sweep/collect.py
```
To rerun the cases themselves you need a Slurm cluster; the scripts use `$HOME` for their working directory and expect a `logs/` folder there (create it first). Those cluster scripts were **not** rerun from this copy.

### 3. Severson early cycle-life pipeline
There are two ways to run it.

* **Smoke test on fake files (about 15 s).** It exercises the code on small generated files with the same layout as the real ones. Its numbers mean nothing.
  ```
  cd battery-portfolio
  .venv/bin/pip install -r requirements-severson.txt
  cd severson
  ../.venv/bin/python make_synthetic.py /tmp/smoke/raw
  ../.venv/bin/python severson_pipeline_v2.py /tmp/smoke/raw/b1.mat /tmp/smoke/raw/b2.mat /tmp/smoke/raw/b3.mat /tmp/smoke/out
  ```
* **The real run.** It needs the three batch files (8.27 GB). I ran it as a Slurm job (`severson/run_severson_v2.sbatch`: downloads to node-local scratch, hashes, runs, deletes the raw files). To run it elsewhere, download the three files, then call `severson_pipeline_v2.py` with the three paths, an output folder and optionally a SHA-256 JSON. I did not measure peak memory, so I cannot say what a laptop needs.
* The reported results are in `battery-portfolio/results/severson/` and are described in section 4 of `battery-portfolio/README.md`, including the cleaning rule, both baselines and what is **not** verified (the paper's own baseline numbers; the held-out chemistry is left out).
* `severson/baselines.py` recomputes the two constant baselines from the committed result files in about a second:
  ```
  cd battery-portfolio/severson && ../.venv/bin/python baselines.py
  ```

### 4. Lab (synthetic coin cells; seconds)
Follow [`battery-lab/student/README.md`](battery-lab/student/README.md): create a venv, `pip install -r requirements.txt`, then run `lab_battery_cycling.ipynb`. The questions are in `student/HANDOUT.md`.

The instructor solution, the data generator and the answer key are **kept privately** and are not in this repository, so students can work from the handout without seeing the answer. The data file is committed as generated; this repository does not contain the means to regenerate it.

## What is deliberately not here

* The lab's instructor solution, generator and truth file (kept privately).
* Raw downloaded data (EIS, LG M50, Severson `.mat` files) and anything larger than a few MB.
* Cluster job logs, cluster paths, host names and account identifiers.
* The authors' Severson modelling code: it is under an academic licence. The models here are my own reimplementation, as stated in `battery-portfolio/README.md`.

## Licence

No licence file has been added yet, so by default all rights are reserved. Add one before inviting reuse.
