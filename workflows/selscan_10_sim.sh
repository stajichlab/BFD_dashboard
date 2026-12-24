#!/usr/bin/env bash
# Phase 1 step 10: simulate null alignments (evolver) for the calibration genes.
#SBATCH --job-name=sel10
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_10_%j.log
set -euo pipefail
module load paml/4.10.10
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/selscan/10_simulate_null.py --real $D/ony30 --out $D/ony30sim --ogs $D/ony30sim/all.txt
