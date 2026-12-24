#!/usr/bin/env bash
# Phase 1 step 4 array: one task per list chunk. Submit: sbatch --array=0-21 workflows/selscan_04_array.sh
#SBATCH --job-name=sel04a
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_04a_%A_%a.log
set -euo pipefail
module load mafft/7.505
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/screen
L=$D/lists/chunk_$(printf '%02d' $SLURM_ARRAY_TASK_ID)
python3 $P/bin/selscan/04_codon_align.py --dir $D --ogs $L
