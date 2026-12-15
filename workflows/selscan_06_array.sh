#!/usr/bin/env bash
# Phase 1 step 6 array: codeml site models, one task per list chunk (restartable: finished OGs are skipped).
# Submit: sbatch --array=0-163%40 workflows/selscan_06_array.sh
#SBATCH --job-name=sel06a
#SBATCH -p epyc
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 12:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_06a_%A_%a.log
set -euo pipefail
module load paml/4.10.10
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 $P/bin/selscan/06_codeml_sites.py --dir $D/ony30 --tree $D/species_tree/ony53.treefile --ogs $D/ony30/lists/c$(printf '%03d' $SLURM_ARRAY_TASK_ID)
