#!/usr/bin/env bash
# Phase 3 calibration step 3: collect the simulated-null results with the same collector as the real screen.
# Read the uncorrected M7-M8 rate in results/summary.txt: it is the false-positive rate of the gene-tree screen
# under a null with no positive selection. Compare it with the 11.5% seen in the real secreted set (README step 16d).
#SBATCH --job-name=sel31
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_31_%j.log
set -euo pipefail
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/secretome_sim
python3 $P/bin/selscan/07_collect.py --dir $D --out $D/results
