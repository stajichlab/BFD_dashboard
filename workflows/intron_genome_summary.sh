#!/usr/bin/bash
#SBATCH -p epyc -c 4 --mem 32G --time 6:00:00 -J intron_sum
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/intron_sum.%j.log
set -euo pipefail
ROOT=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
OUT=${OUT:-$ROOT/docs/intron_survey/$(date +%F)}
/usr/bin/python3.12 $ROOT/bin/intron_genome_summary.py --outdir "$OUT" \
  --exclude $ROOT/docs/coverage/2026-12-06/exclude_genomes.tsv --threads 4 --mem 24GB --tmp "${SCRATCH:?}"
