#!/usr/bin/env bash
# Phase 2 step 0: edge-trim the alignments of ALL 2,455 genes (rule 05c, fixed in phase 1), skipping genes already trimmed.
#SBATCH --job-name=sel12
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_12_%j.log
set -euo pipefail
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
mkdir -p $D/ony30trim/aln $D/ony30bs
ls $D/ony30/aln/*.codon.phy | sed 's#.*/##; s#\.codon\.phy##' | sort > $D/ony30bs/all_ogs.txt
ls $D/ony30trim/aln/*.codon.phy | sed 's#.*/##; s#\.codon\.phy##' | sort > $D/ony30bs/already_trimmed.txt
comm -23 $D/ony30bs/all_ogs.txt $D/ony30bs/already_trimmed.txt > $D/ony30bs/to_trim.txt
wc -l $D/ony30bs/*.txt
python3 $P/bin/selscan/05c_trim_edges.py --src $D/ony30 --ogs $D/ony30bs/to_trim.txt --out $D/ony30trim
ls $D/ony30trim/aln/*.codon.phy | wc -l
