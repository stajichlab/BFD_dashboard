#!/usr/bin/env bash
# Phase 3: codeml site models with gene trees on secreted multi-copy orthogroups. Submit: sbatch --array=0-N%40 workflows/selscan_18_array.sh
#SBATCH --job-name=sel18
#SBATCH -p epyc
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 12:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_18_%A_%a.log
set -euo pipefail
module load paml/4.10.10
module load fasttree/2.1.11
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/secretome
python3 $P/bin/selscan/18_codeml_genetree.py --dir $D --ogs $D/lists/chunk_$(printf '%03d' $SLURM_ARRAY_TASK_ID)
