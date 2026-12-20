#!/bin/bash
#SBATCH -p cpu-spot
#SBATCH -J pybamm-env2
#SBATCH --time=00:20:00
#SBATCH -o logs/setup2_%j.out
set -euo pipefail
cd $HOME/battery-sweep
uvenv/bin/uv pip install -q --python venv/bin/python pybamm==26.12.1.0
venv/bin/python -c "import pybamm,numpy,sys;print('pybamm',pybamm.__version__,'numpy',numpy.__version__,sys.version.split()[0], hasattr(numpy,'trapezoid'))"
