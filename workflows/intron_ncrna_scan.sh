#!/bin/bash
#SBATCH --job-name=intron_ncrna
#SBATCH --partition=batch
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --array=0-7
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-11/ncrna/scan_%A_%a.log
# Rfam scan of 500 introns (>= 80 nt) per Tier A genome plus a dinucleotide-shuffled control. See bin/intron_ncrna_scan.py.
set -euo pipefail
REPO=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
OUT=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-11/ncrna
mkdir -p "$OUT"; cd "$REPO"
export PATH=/opt/linux/rocky/8.x/x86_64/pkgs/infernal/1.1.4/bin:$PATH
IDS=$(/usr/bin/python3.12 -c "
import pandas as pd,sys
a=pd.read_csv('docs/intron_survey/2026-12-08/tier_A.tsv',sep='\t').LOCUSTAG.tolist()
k=int('$SLURM_ARRAY_TASK_ID'); print(','.join(a[k::8]))")
/usr/bin/python3.12 bin/intron_ncrna_scan.py --genomes "$IDS" --n 500 --tag "tierA_$SLURM_ARRAY_TASK_ID" --out "$OUT" --cpu 2
