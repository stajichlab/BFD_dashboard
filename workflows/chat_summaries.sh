#!/usr/bin/bash -l
#SBATCH -p highclock -c 8 --mem 48G --time 6:00:00 -J chatsum -o logs/chat/%x.%j.log
# Per-genome summaries of the huge tables (multidomain, gene size, IDP, TF). Submit from the repo root.
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
TABLES=${TABLES:-$ROOT/../Fungi_BFD_runs/tables}
OUT=${OUT:-$ROOT/dist/BFD/data}
: "${SCRATCH:?}"
cd "$ROOT"
/usr/bin/python3.12 bin/chat/build_summaries.py --tables "$TABLES" --out "$OUT" ${ONLY:+--only $ONLY}
/usr/bin/python3.12 bin/chat/build_extras.py --out "$OUT" --manifest-only
