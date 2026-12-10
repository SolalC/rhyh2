#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --job-name=rhyh2_sim
#SBATCH --time=4:00:00
#SBATCH --partition=general
#SBATCH --array 1-540
#SBATCH --account=a_imb_cpdg
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err
# Submit from simulation/slurm/. One scenario per array task (540 scenarios;
# list them with Rscript sim_rhythmic.R --list=1). Set --time and SIM_REPS from
# a timed test task first. Finished scenarios are skipped, so failed tasks can
# be resubmitted.
set -euo pipefail
source "$SLURM_SUBMIT_DIR/../../Code/slurm/common.sh"   # modules, RHYH2_CONFIG
load_modules
export TMPDIR="${TMPDIR:-/tmp}" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR/.."
Rscript sim_rhythmic.R --task="$SLURM_ARRAY_TASK_ID"
