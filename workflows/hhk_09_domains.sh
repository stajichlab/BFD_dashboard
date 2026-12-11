#!/usr/bin/bash -l
#SBATCH -p short -c 4 --mem 16G --time 1:00:00 -J hhk09 -o logs/hhk/%x.%j.log
# Step 5a: Pfam hits for the dense-tree proteins. Submit from the repo root.
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
PY=${PY:-/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_env/venv/bin/python}
: "${SCRATCH:?}"
cd "$ROOT"
$PY bin/hhk/09_domains.py
