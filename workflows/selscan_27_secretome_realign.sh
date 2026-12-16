#!/usr/bin/env bash
# Re-align the 12 secretome M7-M8 hits with MAFFT L-INS-i and re-run codeml (alignment-sensitivity check). Submit: sbatch --array=0-11 workflows/selscan_27_secretome_realign.sh
#SBATCH --job-name=sel27
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 02:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_27_%A_%a.log
set -euo pipefail
module load mafft/7.505
module load paml/4.10.10
module load fasttree/2.1.11
export SEL_MIN_SEQ=10
export SEL_MAFFT_ARGS="--localpair --maxiterate 1000"
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/secretome_alt
L=$D/lists/o$(printf '%02d' $SLURM_ARRAY_TASK_ID)
python3 $P/bin/selscan/04_codon_align.py --dir $D --ogs $L
python3 $P/bin/selscan/18_codeml_genetree.py --dir $D --ogs $L
