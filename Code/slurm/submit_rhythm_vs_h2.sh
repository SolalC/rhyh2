#!/bin/bash
# Submit the per-tissue rhythm tests, then the merge/plot step once they have all
# ended (afterany: it reports any tissue that failed). Run from Code/slurm/.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
mkdir -p logs
jid=$(sbatch --parsable rhythm_vs_h2.slurm)
cid=$(sbatch --parsable --dependency=afterany:"${jid%%;*}" rhythm_vs_h2_combine.slurm)
echo "Rhythm tests: job $jid; merge and plots: job $cid (starts when $jid ends)"
