#!/usr/bin/env bash
#SBATCH --job-name=sel03b
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_03b_%j.log
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/selscan/03b_extract_og_list.py --ony $D --taxa $D/ony30/taxa_codeml.tsv --out $D/secretome
