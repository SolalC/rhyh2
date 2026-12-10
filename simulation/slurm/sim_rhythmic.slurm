#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --job-name=rhyh2_sim
#SBATCH --time=3:00:00
#SBATCH --partition=general
#SBATCH --array 1-540
#SBATCH --account=a_imb_cpdg
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err
# Submit from simulation/slurm/. One scenario per array task (540 scenarios;
# list them with Rscript sim_rhythmic.R --list=1). Arguments after the script
# name are passed to sim_rhythmic.R, e.g. sbatch sim_rhythmic.slurm --reps=10 --out=<dir>.
# Default 500 replicates; the slowest (null) scenario took ~11 s per replicate.
# Finished scenarios are skipped and unfinished ones resume, so failed tasks can
# be resubmitted.
set -euo pipefail
source "$SLURM_SUBMIT_DIR/../../Code/slurm/common.sh"   # modules, RHYH2_CONFIG
load_modules
export TMPDIR="${TMPDIR:-/tmp}" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR/.."
Rscript sim_rhythmic.R --task="$SLURM_ARRAY_TASK_ID" "$@"
