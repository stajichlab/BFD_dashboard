#!/usr/bin/bash -l
#SBATCH -p epyc -c 4 --mem 8G --time 4:00:00 -J train_src
#SBATCH -o train_src.%j.log
# Table of how gene-prediction parameters were trained per genome. See bin/training_source_summary.py.
# Submit from the BFD_dashboard root: sbatch workflows/training_source_summary.sh   (OUTDIR=... to override)
set -euo pipefail
REPO="${REPO:-/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard}"
OUTDIR="${OUTDIR:-$REPO/docs/training_source/$(date +%F)}"
/usr/bin/python3.12 "$REPO/bin/training_source_summary.py" --outdir "$OUTDIR" --threads 8
