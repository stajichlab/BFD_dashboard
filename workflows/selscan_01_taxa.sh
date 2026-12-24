#!/usr/bin/env bash
#SBATCH --job-name=sel01
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_01_%j.log
set -euo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
atlas_env/venv/bin/python bin/selscan/01_select_taxa.py
