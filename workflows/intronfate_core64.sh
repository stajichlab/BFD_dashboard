#!/usr/bin/env bash
# Align the core-64 ortholog families (tiers B and C) with MAFFT, then run intronfate analyze on each tier.
# Restartable: existing alignments are kept. Plan: docs/orthology/intronfate_plan.md
#SBATCH --job-name=if_core64
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core64/if_core64_%j.log

set -euo pipefail
module load apptainer
O=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core64
SIF=/rhome/jstajich/projects/containers/orthofinder_container/orthofinder-3.2.sif
IF=/rhome/jstajich/cargo_tgt_tol/release/intronfate
REPO=/bigdata/stajichlab/jstajich/projects/intronfate_main
TREE=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/docs/orthology/core64_candidate_pruned.nwk
export APPTAINER_TMPDIR="${SCRATCH:?}"
cd "$O"
echo "start $(date -Is) on $(hostname)"
for T in B_partial C_hog; do
    apptainer exec --cleanenv --bind /bigdata:/bigdata "$SIF" bash "$REPO/scripts/align_families.sh" \
        "families/$T/families" "alignments/$T" "$SLURM_CPUS_PER_TASK"
    echo "aligned $T $(date -Is)"
    "$IF" -v analyze \
        --gff-dir genomes --gff-ext gff \
        --proteins-dir genomes --proteins-ext protein.faa \
        --msa-dir "alignments/$T" --msa-ext aln.fasta \
        --taxon-map "families/$T/taxon_map.tsv" \
        -t "$TREE" -m dollo,mp,counts \
        --combine --combined-only -o "results_intronfate/$T"
    echo "intronfate $T done $(date -Is)"
done
echo "end $(date -Is)"
