#!/usr/bin/env bash
# OG0006241 follow-up: site models on region and copy-number variants. Submit: sbatch --array=0-5 workflows/selscan_26_og6241.sh
#SBATCH --job-name=sel26
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_26_%A_%a.log
set -euo pipefail
module load paml/4.10.10
module load fasttree/2.1.11
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/og6241
V=(V_full9 V_block9 V_nterm9 V_one_s004 V_one_s006 V_oneblock_s004)
python3 $P/bin/selscan/18_codeml_genetree.py --dir $D --ogs $D/lists/${V[$SLURM_ARRAY_TASK_ID]}
