#!/usr/bin/env bash
# Phase 2b: stem-only tests of the control clades (diagnostic, first 25 chunks = 300 genes). Submit: sbatch --array=0-200%60 workflows/selscan_13_array_ctl.sh
#SBATCH --job-name=sel13e
#SBATCH -p epyc
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 12:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_13e_%A_%a.log
set -euo pipefail
module load paml/4.10.10
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 $P/bin/selscan/13_codeml_branchsite.py --src $D/ony30trim --out $D/ony30bs4 --tree $D/species_tree/ony53.treefile \
  --taxa $D/ony30/taxa_codeml.tsv --fg $P/docs/analyses/onygenales_selection/data/foregrounds_stem_controls.tsv --ogs $D/ony30bs4/lists/e$(printf '%04d' $SLURM_ARRAY_TASK_ID)
