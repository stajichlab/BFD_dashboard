#!/usr/bin/env bash
# Phase 3: codon alignment of secreted OGs (04 with SEL_MIN_SEQ=10). Submit: sbatch --array=0-N workflows/selscan_04_array_secretome.sh
#SBATCH --job-name=sel04s
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_04s_%A_%a.log
set -euo pipefail
module load mafft/7.505
export SEL_MIN_SEQ=10
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/secretome
python3 $P/bin/selscan/04_codon_align.py --dir $D --ogs $D/lists/chunk_$(printf '%03d' $SLURM_ARRAY_TASK_ID)
