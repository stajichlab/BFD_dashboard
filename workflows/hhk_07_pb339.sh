#!/usr/bin/bash -l
#SBATCH -p short -c 8 --mem 16G --time 1:00:00 -J hhk07 -o logs/hhk/%x.%j.log
# Step 7: origin test of the Pb339 ONT contig carrying the Aspergillus-like group III kinase. Submit from the repo root.
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
PY=${PY:-/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_env/venv/bin/python}
: "${SCRATCH:?}"
module load ncbi-blast
cd "$ROOT"
$PY bin/hhk/07_pb339_origin.py --scratch "$SCRATCH"
