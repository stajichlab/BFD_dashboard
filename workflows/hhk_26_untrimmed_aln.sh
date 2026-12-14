#!/usr/bin/bash -l
#SBATCH -p short -c 8 --mem 16G --time 1:00:00 -J hhk26aln -o logs/hhk/%x.%j.log
# Untrimmed MAFFT alignment of the dense set (same mafft call as workflows/hhk_04_dense_tree.sh), used for region cuts and codon alignments.
set -euo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
module load mafft/7.505
D=docs/analyses/hhk_drk1/data
mafft --auto --thread ${SLURM_CPUS_PER_TASK:-8} $D/g3dense_seqs.faa > $D/g3dense.untrimmed.aln.fa
