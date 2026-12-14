#!/usr/bin/bash -l
#SBATCH -p short -c 8 --mem 32G --time 1:00:00 -J hhk06 -o logs/hhk/%x.%j.log
# Step 6: Pb339 ONT contig check and re-search of the Onygenales genomes without a group III protein. Submit from the repo root.
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
PY=${PY:-/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_env/venv/bin/python}
: "${SCRATCH:?}"
module load ncbi-blast
cd "$ROOT"
echo "== Pb339 contig"; $PY bin/hhk/06_pb339_contig.py > docs/analyses/hhk_drk1/data/pb339_contig.txt 2>&1 || true; cat docs/analyses/hhk_drk1/data/pb339_contig.txt
echo "== missing search"; $PY bin/hhk/06_missing_search.py --scratch "$SCRATCH"
