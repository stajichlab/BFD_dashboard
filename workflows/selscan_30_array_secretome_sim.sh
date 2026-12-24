#!/usr/bin/env bash
# Phase 3 calibration step 2: the secretome screen's own codeml scheme on the simulated null alignments.
# 18_codeml_genetree.py rebuilds a FastTree gene tree from each simulated alignment, so the calibration includes
# gene-tree estimation error, which is what distinguishes this set from the phase 1 (species tree) calibration.
# Submit: sbatch --array=0-N --dependency=afterok:<sel29 job> workflows/selscan_30_array_secretome_sim.sh
# (N is printed by 28_secretome_sim_list.py.)
#SBATCH --job-name=sel30
#SBATCH -p epyc
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 12:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_30_%A_%a.log
set -euo pipefail
module load paml/4.10.10
module load fasttree/2.1.11
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/secretome_sim
python3 $P/bin/selscan/18_codeml_genetree.py --dir $D --ogs $D/lists/chunk_$(printf '%03d' $SLURM_ARRAY_TASK_ID)
