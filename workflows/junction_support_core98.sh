#!/usr/bin/env bash
#SBATCH --job-name=junc98
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core98/junc98_%j.log
set -euo pipefail
B=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core98
D=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/docs/orthology
/usr/bin/python3.12 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/orthology/junction_support.py --map $B/input_map.tsv --genomes $B/genomes --families $B/families --out $D/junction_support_core98
