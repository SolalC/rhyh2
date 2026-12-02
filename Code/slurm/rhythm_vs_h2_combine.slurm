#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --job-name=rhyh2_rhythm_vs_h2_combine
#SBATCH --time=01:00:00
#SBATCH --partition=general
#SBATCH --account=a_imb_cpdg
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err
# Merge the per-tissue rhythm tests with the GCTA fits, write the CSVs and plots.
set -euo pipefail
source "$SLURM_SUBMIT_DIR/common.sh"
load_modules
cd "$CODE_DIR"
Rscript rhythm_vs_h2.R --combine
