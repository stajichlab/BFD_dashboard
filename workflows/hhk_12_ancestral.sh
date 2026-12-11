#!/usr/bin/bash -l
#SBATCH -p short -c 4 --mem 16G --time 1:00:00 -J hhk12 -o logs/hhk/%x.%j.log
# Step 5d: ancestral reconstruction of the N-terminal segment length and the tree figure. Submit from the repo root.
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
cd "$ROOT"
Rscript bin/hhk/12_ancestral_tree.R
