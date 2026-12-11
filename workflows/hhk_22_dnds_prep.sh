#!/usr/bin/bash -l
#SBATCH -p short -c 2 --mem 16G --time 1:00:00 -J hhk22prep -o logs/hhk/%x.%j.log
set -uo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_env/venv/bin/python bin/hhk/22_dnds_prep.py
