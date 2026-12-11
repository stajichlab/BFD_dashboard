#!/usr/bin/bash -l
#SBATCH -p short -c 16 --mem 64G --time 2:00:00 -J hhk02 -o logs/hhk/%x.%j.log
# Steps 2-3 of the HHK/Drk1 survey: extract group III HHKs, align, build a tree. Submit from the repo root.
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
PY=${PY:-/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_env/venv/bin/python}
: "${SCRATCH:?}"
module load MMseqs2/17-b804f
module load mafft/7.505
module load fasttree/2.1.11
cd "$ROOT"
export SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-16}
$PY bin/hhk/02_hhk_tree.py --scratch "$SCRATCH"
