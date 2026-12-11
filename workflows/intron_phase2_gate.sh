#!/bin/bash
#SBATCH --job-name=intron_gate
#SBATCH --partition=batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-11/gate_%j.log
# Phase 2 gate (spec section "Phase 2 gate: fixed values", commit e6a816c).
# Step 1: build 60-nt windows (introns and CDS control). Step 2: k-mer classifier, nulls, bootstrap.
set -euo pipefail
REPO=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
OUT=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-11
mkdir -p "$OUT"; cd "$REPO"
PY=/usr/bin/python3.12
if [ ! -s "$OUT/gate_windows.parquet" ]; then
  $PY bin/gate_windows.py --genomes docs/intron_survey/2026-12-08/genomes_AB.tsv --out "$OUT/gate_windows.parquet.tmp"
  mv "$OUT/gate_windows.parquet.tmp" "$OUT/gate_windows.parquet"
  mv "$OUT/gate_windows.parquet.tmp.control_log.tsv" "$OUT/gate_windows.control_log.tsv"
fi
$PY bin/phase2_gate.py --windows "$OUT/gate_windows.parquet" --outdir "$OUT" --boot 1000
