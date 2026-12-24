#!/usr/bin/env bash
#SBATCH --job-name=sel21
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_21_%j.log
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/selscan/21_secretome_hits.py --ony $D --tables /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/BFD_function_full/tables
