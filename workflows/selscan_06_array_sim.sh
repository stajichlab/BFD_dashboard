#!/usr/bin/env bash
# Phase 1 step 10b: codeml site models on the simulated null alignments. Submit: sbatch --array=0-10 --dependency=afterok:<sim job> workflows/selscan_06_array_sim.sh
#SBATCH --job-name=sel06s
#SBATCH -p epyc
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 12:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_06s_%A_%a.log
set -euo pipefail
module load paml/4.10.10
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 $P/bin/selscan/06_codeml_sites.py --dir $D/ony30sim --tree $D/species_tree/ony53.treefile --ogs $D/ony30sim/lists/s$(printf '%03d' $SLURM_ARRAY_TASK_ID)
