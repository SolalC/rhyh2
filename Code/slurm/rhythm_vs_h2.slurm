#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --job-name=rhyh2_rhythm_vs_h2
#SBATCH --time=04:00:00
#SBATCH --partition=general
#SBATCH --array 1-60
#SBATCH --account=a_imb_cpdg
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err
# Expression rhythm test per tissue (one tissue per array task) on the genes
# with a usable GCTA rhythmic fit; tasks beyond the number of tissues exit at
# once. Merge and plot with rhythm_vs_h2_combine.slurm (submit_rhythm_vs_h2.sh
# chains the two).
set -euo pipefail
source "$SLURM_SUBMIT_DIR/common.sh"
load_modules
cd "$CODE_DIR"
Rscript rhythm_vs_h2.R --tissue-index="$SLURM_ARRAY_TASK_ID"
