#!/bin/bash
#SBATCH -p cpu-spot
#SBATCH -J dfn-sweep
#SBATCH --array=0-14
#SBATCH --time=00:15:00
#SBATCH --cpus-per-task=1
#SBATCH --requeue
#SBATCH -o logs/case_%a_%A.out
cd $HOME/battery-sweep
export OMP_NUM_THREADS=1
venv/bin/python sweep_case.py $SLURM_ARRAY_TASK_ID $HOME/battery-sweep/results
