#!/usr/bin/env bash
# OrthoFinder 3.2 core run (64 genomes). Full run: DIAMOND, MCL, MSA gene trees (default famsa + FastTree),
# species tree from single-copy orthogroups. Restartable: if the results directory exists, resume with -b.
#SBATCH --job-name=of_core64
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=64
#SBATCH --mem=256G
#SBATCH --time=48:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core64/of_core64_%j.log

set -euo pipefail
module load apptainer
O=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core64
SIF=/rhome/jstajich/projects/containers/orthofinder_container/orthofinder-3.2.sif
export APPTAINER_TMPDIR="${SCRATCH:?}"
cd "$O"
echo "start $(date -Is) on $(hostname)"
if [ -d "$O/results/Results_core64" ]; then
    echo "results exist: restarting with -b"
    apptainer exec --bind /bigdata:/bigdata "$SIF" orthofinder -b "$O/results/Results_core64" -t "$SLURM_CPUS_PER_TASK" -a 16
else
    apptainer exec --bind /bigdata:/bigdata "$SIF" orthofinder -f "$O/proteomes" -M msa -S diamond \
        -t "$SLURM_CPUS_PER_TASK" -a 16 -o "$O/results" -n core64
fi
echo "end $(date -Is)"
