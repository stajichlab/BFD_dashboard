#!/usr/bin/env bash
# Phase 1 step 8: annotate results and candidate hits. Env: RES (results dir from 07_collect.py).
#SBATCH --job-name=sel08
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_08_%j.log
set -euo pipefail
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
$P/atlas_env/venv/bin/python $P/bin/selscan/08_annotate_hits.py --res "$RES" --ony /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
