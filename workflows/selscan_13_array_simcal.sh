#!/usr/bin/env bash
# Phase 2 calibration: branch-site test on the null-simulated alignments (ony30sim; no positive selection). Submit: sbatch --array=0-N workflows/selscan_13_array_simcal.sh
#SBATCH --job-name=sel13s
#SBATCH -p epyc
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 12:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_13s_%A_%a.log
set -euo pipefail
module load paml/4.10.10
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 $P/bin/selscan/13_codeml_branchsite.py --src $D/ony30sim --out $D/ony30sim_bs --tree $D/species_tree/ony53.treefile \
  --taxa $D/ony30/taxa_codeml.tsv --fg $P/docs/analyses/onygenales_selection/data/foregrounds_calibration.tsv --ogs $D/ony30sim_bs/lists/s_$(printf '%02d' $SLURM_ARRAY_TASK_ID)
