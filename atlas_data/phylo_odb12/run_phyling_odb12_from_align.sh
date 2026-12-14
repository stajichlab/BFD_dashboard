#!/usr/bin/bash -l
#SBATCH -p epyc -c 2 --mem 8gb --time 72:00:00 -J odb12_from_align
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_data/logs/phyling_odb12_from_align.%j.log
# Filter, concat and FastTree for the odb12 tree, starting from the finished alignment (SLURM 32848472, 2026-12-09).
# Uses a modified copy of nf_phyling 52b694f356 (nf_from_align/) in which only the align step is replaced.
set -euo pipefail
PH=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_data/phylo_odb12
export NXF_SINGULARITY_CACHEDIR=/bigdata/stajichlab/shared/singularity_cache
export NXF_HOME=/rhome/jstajich/.nextflow
module load singularity
module load nextflow/26.04.3
cd "$PH"
nextflow run "$PH/nf_from_align" \
    -profile singularity_slurm,ucr_hpcc \
    -c "$PH/odb12_phyling.config" \
    -work-dir "$PH/work2" \
    --seq_type protein \
    --input "$PH/pep_fa" \
    --align_dir "$PH/results/protein/align/fungi_odb12-align" \
    --prefix odb12_genus_reps \
    --markerset fungi_odb12 \
    --phyling_db "$PH/phyling_db" \
    --outdir "$PH/results" \
    -resume
