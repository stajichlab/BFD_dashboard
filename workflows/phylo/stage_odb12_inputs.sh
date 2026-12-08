#!/usr/bin/bash -l
#SBATCH -p short -c 2 --mem 4G --time 1:00:00 -J odb12_stage
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_data/logs/odb12_stage.%j.log
# Stage proteomes and the marker set for the odb12 reference tree. Reuses the v0 plain FASTA files where the tip is the same genome.
set -euo pipefail
ROOT=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
P=$ROOT/atlas_data/phylo_odb12; V0=$ROOT/atlas_data/phylo/pep_fa
mkdir -p "$P/pep_fa" "$P/phyling_db"
[ -d "$P/phyling_db/fungi_odb12" ] || cp -r "$HOME/.phyling/fungi_odb12" "$P/phyling_db/fungi_odb12"
n=0; l=0
# awk -F'\t' keeps empty fields (bash read with a tab IFS collapses them). Columns: 1 LOCUSTAG, 9 pep_path.
while IFS=$'\t' read -r t pep; do
  [ "$t" = "LOCUSTAG" ] && continue
  out="$P/pep_fa/$t.fa"
  [ -s "$out" ] && continue
  if [ -s "$V0/$t.fa" ]; then ln -s "$V0/$t.fa" "$out"; l=$((l+1))
  else zcat "$pep" > "$out.tmp" && mv "$out.tmp" "$out"; n=$((n+1)); fi
done < <(awk -F'\t' '{print $1"\t"$9}' "$P/tips.tsv")
echo "linked $l, decompressed $n; total $(ls "$P/pep_fa" | wc -l)"
