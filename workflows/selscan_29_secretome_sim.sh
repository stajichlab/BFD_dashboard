#!/usr/bin/env bash
# Phase 3 calibration step 1: simulate null alignments (PAML evolver, M7, no positive selection) for a subset of the
# secreted orthogroups, using each gene's own fitted gene tree, kappa, codon frequencies and beta classes.
# Run after the secretome screen has been collected (workflows/selscan_20_collect_secretome.sh).
#SBATCH --job-name=sel29
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 04:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_29_%j.log
set -euo pipefail
module load paml/4.10.10
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 $P/bin/selscan/28_secretome_sim_list.py --results $D/secretome/results/site_model_results.tsv.gz --out $D/secretome_sim
python3 $P/bin/selscan/10_simulate_null.py --real $D/secretome --out $D/secretome_sim --ogs $D/secretome_sim/all.txt
