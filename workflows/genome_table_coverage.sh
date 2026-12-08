#!/usr/bin/bash -l
#SBATCH -p epyc -c 4 --mem 32G --time 6:00:00 -J tbl_coverage
#SBATCH -o tbl_coverage.%j.log
# 1) per-table genome coverage, 2) cleanup audit (retired/replaced/suppressed, genomes without gene models).
# Submit from the BFD_dashboard root: sbatch workflows/genome_table_coverage.sh
# Overrides: TABLES=/path  OUTDIR=/path
set -euo pipefail
REPO="${REPO:-/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard}"
TABLES="${TABLES:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables}"
OUTDIR="${OUTDIR:-$REPO/docs/coverage/$(date +%F)}"
TMP="${SCRATCH:?SCRATCH not set}"
/usr/bin/python3.12 "$REPO/bin/genome_table_coverage.py" --tables "$TABLES" --outdir "$OUTDIR" --tmp "$TMP"
/usr/bin/python3.12 "$REPO/bin/genome_cleanup_audit.py" --coverage "$OUTDIR/coverage_long.parquet" --outdir "$OUTDIR"
