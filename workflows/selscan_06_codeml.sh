#!/usr/bin/env bash
# Phase 1 step 6: codeml site models for a list of orthogroups. Env: DIR, TREE, LIST.
#SBATCH --job-name=sel06
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_06_%j.log
set -euo pipefail
module load paml/4.10.10
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
python3 $P/bin/selscan/06_codeml_sites.py --dir "$DIR" --tree "$TREE" --ogs "$LIST"
