#!/usr/bin/env bash
#SBATCH --job-name=sel11
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_11_%j.log
set -euo pipefail
python3 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/selscan/11_final_tables.py --res /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/ony30/results
