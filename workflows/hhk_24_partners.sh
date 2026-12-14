#!/usr/bin/bash -l
#SBATCH -p short -c 2 --mem 64G --time 1:00:00 -J hhk24partners -o logs/hhk/%x.%j.log
set -uo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
atlas_env/venv/bin/python bin/hhk/24_partners.py
