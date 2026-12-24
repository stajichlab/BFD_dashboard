#!/usr/bin/env bash
#SBATCH --job-name=sel09
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_09_%j.log
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/selscan/09_retest_compare.py --res $D/ony30/results --trim $D/ony30trim
