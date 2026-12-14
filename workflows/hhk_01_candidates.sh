#!/usr/bin/bash -l
#SBATCH -p short -c 4 --mem 32G --time 0:30:00 -J hhk01 -o logs/hhk/%x.%j.log
# Step 1 of the HHK/Drk1 survey: list hybrid histidine kinases in BFD. Submit from the repo root.
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
: "${SCRATCH:?}"
cd "$ROOT"
python3 bin/hhk/01_hhk_candidates.py --tmp "$SCRATCH"
