#!/bin/bash
#SBATCH -p epyc,intel -N 1 -n 1 -c 16 --mem=48G -t 24:00:00 --array=0-3
#SBATCH -J odb12_ft_fu -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_data/logs/odb12_ft_fu.%A_%a.log
# FastTree follow-up runs on the odb12 concatenation: noise baseline (seeds 2, 3) and BUSCO-floor test (>=20, >=30).
D=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_data/phylo_odb12
IMG=/bigdata/stajichlab/shared/singularity_cache/quay.io-biocontainers-fasttree-2.2.0--h7b50bb2_1.img
FULL=$D/results/protein/buildtree/protein-odb12_genus_reps-taxa_1810.fungi_odb12.fa
F=$D/followup
case $SLURM_ARRAY_TASK_ID in
 0) IN=$FULL;  OUT=seed2;     OPT="-seed 2";;
 1) IN=$FULL;  OUT=seed3;     OPT="-seed 3";;
 2) IN=$F/subset_busco_ge20.fa; OUT=busco_ge20; OPT="";;
 3) IN=$F/subset_busco_ge30.fa; OUT=busco_ge30; OPT="";;
esac
export OMP_NUM_THREADS=16
singularity exec --no-home $IMG FastTreeMP -lg -nosupport $OPT $IN > $F/$OUT.nosupport.treefile 2> $F/$OUT.nosupport.log
