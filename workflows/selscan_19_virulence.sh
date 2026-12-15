#!/usr/bin/env bash
#SBATCH --job-name=sel19
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_19_%j.log
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/selscan/19_virulence_annotate.py --ony $D --out $D/virulence
