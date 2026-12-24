#!/usr/bin/env bash
# Phase 3: diamond search of all proteins of the 30 codeml taxa against PHI-base (current release, downloaded 2026-12-14).
#SBATCH --job-name=sel17
#SBATCH -p short
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_17_%j.log
set -euo pipefail
module load diamond/2.1.24
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
P=$D/phibase
tail -n +2 $D/ony30/taxa_codeml.tsv | cut -f1 | while read t; do cat $D/proteomes/$t.faa; done > $P/query30.faa
grep -c '^>' $P/query30.faa
diamond makedb --in $P/phi-base_current.fas -d $P/phibase --quiet
diamond blastp -q $P/query30.faa -d $P/phibase -o $P/phibase_hits.tsv -p 8 --evalue 1e-10 --max-target-seqs 5 --sensitive --quiet \
  --outfmt 6 qseqid sseqid pident length qcovhsp scovhsp evalue bitscore stitle
wc -l $P/phibase_hits.tsv
zstd -q -f -T0 $P/query30.faa -o $P/query30.faa.zst && rm $P/query30.faa
