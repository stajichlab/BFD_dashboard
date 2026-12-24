#!/usr/bin/env bash
#SBATCH --job-name=sel14
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_14_%j.log
set -euo pipefail
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53
python3 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/selscan/14_collect_branchsite.py --dir $D/ony30bs,$D/ony30bs2,$D/ony30bs3 --res $D/ony30bs/results --annot $D/ony30/results/og_annotation.tsv.gz
