#!/usr/bin/bash -l
#SBATCH -p short -c 2 --mem 8G --time 0:30:00 -J hhk25tree -o logs/hhk/%x.%j.log
set -euo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
module load R/4.5.2 2>/dev/null || true
Rscript bin/hhk/25_stepc_tree.R
