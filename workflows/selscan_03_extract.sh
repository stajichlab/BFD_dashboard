#!/usr/bin/env bash
# Phase 1 step 3: choose single-copy orthogroups and extract protein+CDS. Env: MAXOG (test mode), OUTSUB (output subfolder name).
#SBATCH --job-name=sel03
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_03_%j.log
set -euo pipefail
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
O=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
OUT=$O/${OUTSUB:-screen}
mkdir -p "$OUT"
python3 $P/bin/selscan/03_extract_og.py --of $O/results/Results_ony53 --taxa $P/docs/analyses/onygenales_selection/data/taxa.tsv --out "$OUT" --max-og ${MAXOG:-0}
