#!/bin/bash
# Phase 2 gate follow-ups (spec section "Phase 2 gate follow-ups: fixed rules", 2026-12-14).
# Usage: sbatch --export=ALL,STEP=windows|f5f2f3|f4|f1 intron_gate_followup.sh
#SBATCH --job-name=gate_fu
#SBATCH --partition=batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-14/gate_fu_%x_%j.log
set -euo pipefail
REPO=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard_wt_gate2
OUT=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-14
mkdir -p "$OUT"; cd "$REPO"; PY=/usr/bin/python3.12
case "${STEP:?STEP not set}" in
  windows)
    $PY bin/gate_followup_windows.py --genomes docs/intron_survey/2026-12-08/genomes_AB.tsv --out "$OUT/followup_windows.parquet.tmp"
    mv "$OUT/followup_windows.parquet.tmp" "$OUT/followup_windows.parquet"
    mv "$OUT/followup_windows.parquet.tmp.inter_log.tsv" "$OUT/followup_windows.inter_log.tsv" ;;
  f5f2f3) $PY bin/gate_followup_analysis.py --new-windows "$OUT/followup_windows.parquet" --outdir "$OUT/f5f2f3" --only F5,F2,F3 ;;
  f4)     $PY bin/gate_followup_analysis.py --new-windows "$OUT/followup_windows.parquet" --outdir "$OUT/f4" --only F4 ;;
  f1)     $PY bin/gate_followup_analysis.py --new-windows "$OUT/followup_windows.parquet" --outdir "$OUT/f1" --only F1 ;;
  *) echo "unknown STEP"; exit 2 ;;
esac
