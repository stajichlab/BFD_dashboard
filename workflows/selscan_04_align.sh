#!/usr/bin/env bash
# Phase 1 step 4: codon alignment + filters for a list of orthogroups. Env: DIR (analysis subfolder), LIST (file with one OG per line)
#SBATCH --job-name=sel04
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_04_%j.log
set -euo pipefail
module load mafft/7.505
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
python3 $P/bin/selscan/04_codon_align.py --dir "$DIR" --ogs "$LIST"
