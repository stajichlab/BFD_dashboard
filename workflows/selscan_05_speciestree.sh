#!/usr/bin/env bash
# Phase 1 step 5: concatenated alignment and IQ-TREE species tree (LG+G4, 1000 UFBoot, single model, no partitions).
#SBATCH --job-name=sel05
#SBATCH -p epyc
#SBATCH -c 16
#SBATCH --mem=24G
#SBATCH -t 12:00:00
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/logs/selscan_05_%j.log
set -euo pipefail
module load iqtree/3.0.1
P=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
O=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/species_tree
mkdir -p $O
[ -s $O/concat.faa ] || python3 $P/bin/selscan/05_species_tree_aln.py --of /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53/results/Results_ony53 --taxa $P/docs/analyses/onygenales_selection/data/taxa.tsv --out $O
IQ=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree)
echo "using $IQ"
$IQ -s $O/concat.faa -m LG+G4 -B 1000 -T $SLURM_CPUS_PER_TASK --prefix $O/ony53 -redo
