#!/usr/bin/bash -l
#SBATCH -p short -c 16 --mem 64G --time 2:00:00 -J hhk04 -o logs/hhk/%x.%j.log
# Step 4: dense Onygenales group III HHK tree (MAFFT, 50% gap trim, IQ-TREE LG+F+G4, 1000 UFBoot + 1000 SH-aLRT).
# Submit from the repo root. Output: docs/analyses/hhk_drk1/data/g3dense.*
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
PY=${PY:-/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_env/venv/bin/python}
: "${SCRATCH:?}"
module load mafft/7.505
module load iqtree/2.2.2.6
cd "$ROOT"
D=docs/analyses/hhk_drk1/data
$PY bin/hhk/04_dense_select.py
mafft --auto --thread "${SLURM_CPUS_PER_TASK:-16}" $D/g3dense_seqs.faa > "$SCRATCH/g3dense.mafft.fa"
$PY bin/hhk/04_trim_aln.py "$SCRATCH/g3dense.mafft.fa" $D/g3dense.aln.fa
cd "$SCRATCH"
iqtree2 -s "$ROOT/$D/g3dense.aln.fa" -m LG+F+G4 -B 1000 -alrt 1000 -T "${SLURM_CPUS_PER_TASK:-16}" --prefix g3dense -redo
cp g3dense.treefile "$ROOT/$D/g3dense.treefile"
cp g3dense.iqtree g3dense.log "$ROOT/$D/"
