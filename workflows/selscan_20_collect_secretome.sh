#!/usr/bin/env bash
#SBATCH --job-name=sel20
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_20_%j.log
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/secretome
python3 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/selscan/07_collect.py --dir $D --out $D/results
