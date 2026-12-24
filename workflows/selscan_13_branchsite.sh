#!/usr/bin/env bash
# Phase 2: branch-site tests. Usage: LIST=<list file name in ony30bs/lists> sbatch workflows/selscan_13_branchsite.sh   (or --array with LISTPREFIX)
#SBATCH --job-name=sel13
#SBATCH -p epyc
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 12:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_13_%A_%a.log
set -euo pipefail
module load paml/4.10.10
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
L=${LIST:-b$(printf '%04d' $SLURM_ARRAY_TASK_ID)}
python3 $P/bin/selscan/13_codeml_branchsite.py --src $D/ony30trim --out $D/ony30bs --tree $D/species_tree/ony53.treefile \
  --taxa $D/ony30/taxa_codeml.tsv --fg $P/docs/analyses/onygenales_selection/data/foregrounds.tsv --ogs $D/ony30bs/lists/$L
