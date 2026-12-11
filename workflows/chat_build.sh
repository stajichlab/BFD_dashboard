#!/usr/bin/bash -l
#SBATCH -p highclock -c 8 --mem 48G --time 4:00:00 -J chatbuild -o logs/chat/%x.%j.log
# Build the parquet tables for web/chat.html into dist/BFD/data. Submit from the repo root.
# Add LARGE=1 to also build the big per-hit tables (pfam_by_domain, pfam_by_genome, protein, intergenic_by_genome).
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
TABLES=${TABLES:-$ROOT/../Fungi_BFD_runs/tables}
OUT=${OUT:-$ROOT/dist/BFD/data}
: "${SCRATCH:?}"
cd "$ROOT"
PY=/usr/bin/python3.12
$PY bin/rewrite_parquet.py --tables "$TABLES" --out "$OUT" --only genome pfam_dict genome_pfam_counts genome_protein_len genome_intergenic
$PY bin/rewrite_parquet.py --tables "$TABLES" --out "$OUT" --only genome_features
$PY bin/chat/build_kinase.py --pfam "$TABLES/pfam.parquet" --map config/kinase_family.tsv --out "$OUT"
$PY bin/chat/build_extras.py --tables "$TABLES" --out "$OUT"
if [ "${LARGE:-0}" = 1 ]; then
  $PY bin/rewrite_parquet.py --tables "$TABLES" --out "$OUT" --only protein pfam_by_genome pfam_by_domain intergenic_by_genome
  $PY bin/chat/build_extras.py --out "$OUT" --manifest-only
fi
# Page. The user types the endpoint and key in the page. Nothing from the environment is written.
cp web/chat.html "$ROOT/dist/BFD/index.html"
ls -l "$OUT"
