#!/bin/bash -l
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --job-name=rhyh2_04c_he
#SBATCH --time=12:00:00
#SBATCH --partition=general
#SBATCH --array 1-200
#SBATCH --account=a_imb_cpdg
#SBATCH -o logs/%x_%A_%a.out
#SBATCH -e logs/%x_%A_%a.err
# Step 04c: Haseman-Elston (MINQUE(0)) estimates per gene x tissue, plus phase
# and genotype shuffles (HE_PHASE_SHUFFLES, HE_GENO_SHUFFLES) shared within tissue. One array task per gene chunk, the
# same chunks as step 04 (array size = N_CHUNKS). Finished chunks are skipped.
# Use the config of the GCTA run, e.g. RHYH2_CONFIG=<Code>/config_perm_rhythm.R.
set -euo pipefail
source "$SLURM_SUBMIT_DIR/common.sh"   # submit_all.sh submits from slurm/
load_modules
export TMPDIR="${TMPDIR:-/tmp}"
# One thread per CPU requested (BLAS in R)
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}" MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
Rscript "$CODE_DIR/04c_he.R" --chunk="$SLURM_ARRAY_TASK_ID" ${PERM_SEED:+--perm-seed=$PERM_SEED}
