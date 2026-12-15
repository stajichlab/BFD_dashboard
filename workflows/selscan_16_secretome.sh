#!/usr/bin/env bash
#SBATCH --job-name=sel16
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_16_%j.log
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/selscan/16_secretome_ogs.py --ony $D --tables /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/tables --taxa $D/ony30/taxa_codeml.tsv --out $D/secretome
