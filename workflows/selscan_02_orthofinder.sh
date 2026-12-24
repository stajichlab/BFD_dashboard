#!/usr/bin/env bash
# Phase 1 step 2: build proteome inputs for the 53 selected taxa and run OrthoFinder 3.2 (restartable).
#SBATCH --job-name=sel02of
#SBATCH -p epyc
#SBATCH -c 24
#SBATCH --mem=48G
#SBATCH -t 24:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_02_%j.log
set -euo pipefail
module load apptainer
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
O=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
SIF=/rhome/jstajich/projects/containers/orthofinder_container/orthofinder-3.2.sif
export APPTAINER_TMPDIR="${SCRATCH:?}"
cd "$O"
echo "start $(date -Is) on $(hostname)"
if [ ! -s "$O/input_map.tsv" ]; then
  $P/atlas_env/venv/bin/python $P/bin/orthology/prepare_inputs.py --list $P/docs/analyses/onygenales_selection/data/taxa.tsv --dir "$O"
fi
if [ -d "$O/results/Results_ony53" ]; then
  apptainer exec --bind /bigdata:/bigdata "$SIF" orthofinder -b "$O/results/Results_ony53" -t "$SLURM_CPUS_PER_TASK" -a 8
else
  apptainer exec --bind /bigdata:/bigdata "$SIF" orthofinder -f "$O/proteomes" -M msa -S diamond \
      -t "$SLURM_CPUS_PER_TASK" -a 8 -o "$O/results" -n ony53
fi
echo "end $(date -Is)"
