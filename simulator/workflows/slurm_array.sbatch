#!/bin/bash
#
# One SLURM array job runs every simulation of a parameter table (one line per array task).
# The array task id is the row number of the table and the random seed.
#
# 1. build the executable once on the login node, e.g.
#       make -C src MODEL=activation LC=6 NT=9
# 2. generate the table:   workflows/make_param_table.py --out tables/smooth_l6.dat ...
# 3. submit (N = number of lines of the table; %500 limits the number of concurrent tasks):
#       mkdir -p logs
#       sbatch --array=1-$(grep -vc '^#' tables/smooth_l6.dat)%500 workflows/slurm_array.sbatch \
#           --params tables/smooth_l6.dat --model activation --delta 4
#
# All arguments after the script name are passed on to workflows/run_task.py.
# Adapt the resources below to your cluster (one core and 1 GB per task are enough).
#
#SBATCH --job-name=creevo
#SBATCH --output=logs/%x_%A_%a.log
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH -c 1
#SBATCH --mem=1G
#SBATCH --time=24:00:00
#SBATCH --no-requeue

set -euo pipefail

# directory of this repository (SLURM copies the script, so do not rely on $0)
REPO="${SLURM_SUBMIT_DIR:-$PWD}"

# module load gcc python3     # if your cluster needs it

python3 "$REPO/workflows/run_task.py" --task "$SLURM_ARRAY_TASK_ID" "$@"
