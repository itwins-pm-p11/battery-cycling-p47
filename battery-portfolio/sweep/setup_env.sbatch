#!/bin/bash
#SBATCH -p cpu-spot
#SBATCH -J pybamm-env
#SBATCH --time=00:30:00
#SBATCH -o logs/setup_%j.out
set -euo pipefail
cd $HOME/battery-sweep
cat /etc/os-release | head -2; nproc; free -g | head -2
for p in python3.14 python3.13 python3.12 python3.11 python3.10 python3.9 python3; do command -v $p && $p --version; done
PY=""; for p in python3.12 python3.13 python3.11 python3.14; do command -v $p >/dev/null && PY=$p && break; done
if [ -z "$PY" ]; then
  python3 -m venv uvenv && uvenv/bin/pip install -q uv && uvenv/bin/uv venv --python 3.12 venv
else
  $PY -m venv venv
fi
venv/bin/python --version
venv/bin/pip install -q pybamm==26.12.1.0
venv/bin/python -c "import pybamm,numpy,sys;print('pybamm',pybamm.__version__,'numpy',numpy.__version__,sys.version.split()[0])"
