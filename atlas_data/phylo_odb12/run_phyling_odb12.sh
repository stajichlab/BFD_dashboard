#!/usr/bin/bash -l
#SBATCH -p epyc -c 2 --mem 8gb --time 72:00:00 -J odb12_phyling
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_data/logs/phyling_odb12_driver.%j.log
# nf_phyling driver for the odb12 reference tree (spec docs/superpowers/specs/2026-12-07-bfd-reference-tree-design.md).
# Same workflow commit and container as v0. Marker set fungi_odb12 (OrthoDB 12.0, 1,122 markers).
# Outgroups (5 UniProt reference proteomes, downloaded 2026-12-08, user-approved) are in pep_fa as OG_*.fa.
# Resume: sbatch this file again (-resume).
set -euo pipefail
PH=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_data/phylo_odb12
export NXF_SINGULARITY_CACHEDIR=/bigdata/stajichlab/shared/singularity_cache
export NXF_HOME=/rhome/jstajich/.nextflow
module load singularity
module load nextflow/26.04.3
cd "$PH"
nextflow run stajichlab/nf_phyling -r 52b694f356 \
    -profile singularity_slurm,ucr_hpcc \
    -c "$PH/odb12_phyling.config" \
    -work-dir "$PH/work" \
    --seq_type protein \
    --input "$PH/pep_fa" \
    --prefix odb12_genus_reps \
    --markerset fungi_odb12 \
    --phyling_db "$PH/phyling_db" \
    --outdir "$PH/results" \
    -resume
