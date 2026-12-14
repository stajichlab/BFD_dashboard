#!/bin/bash
#SBATCH --job-name=introner_null
#SBATCH --partition=batch
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-11/introners/null_%j.log
# Introner clustering on 40 Tier A genomes: real introns and dinucleotide-shuffled introns (null), same cd-hit-est settings.
set -euo pipefail
export PATH=/opt/linux/rocky/8.x/x86_64/pkgs/cd-hit/4.8.1:/opt/linux/rocky/8.x/x86_64/pkgs/cd-hit/4.8.1/env/bin:$PATH  # the module file loads miniconda3, which failed in batch (job 32947150)
REPO=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
OUT=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-11/introners
mkdir -p "$OUT"; cd "$REPO"
IN=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-08/cut/introns_AB.parquet
G=docs/intron_survey/2026-12-11/introners/subset_genomes.tsv
/usr/bin/python3.12 bin/introner_cluster.py --introns $IN --name sub_real --outdir "$OUT" --genomes $G --max-per-genome 20000 &
/usr/bin/python3.12 bin/introner_cluster.py --introns $IN --name sub_shuf --outdir "$OUT" --genomes $G --max-per-genome 20000 --shuffle &
wait
