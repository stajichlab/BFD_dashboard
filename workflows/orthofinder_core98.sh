#!/usr/bin/env bash
# Core 98 run: OrthoFinder 3.2, then ortholog families (tiers B and C, MIN=25), MAFFT, intronfate.
# Restartable. Plan: docs/orthology/intronfate_plan.md (addendum for the 98-genome set).
#SBATCH --job-name=of_core98
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=64
#SBATCH --mem=384G
#SBATCH --time=72:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core98/of_core98_%j.log

set -euo pipefail
module load apptainer
O=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core98
SIF=/rhome/jstajich/projects/containers/orthofinder_container/orthofinder-3.2.sif
IF=/rhome/jstajich/cargo_tgt_tol/release/intronfate
REPO=/bigdata/stajichlab/jstajich/projects/intronfate_main
TREE=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/docs/orthology/core98_candidate_pruned.nwk
MIN=25
export APPTAINER_TMPDIR="${SCRATCH:?}"
cd "$O"
echo "start $(date -Is) on $(hostname)"
if [ -d "$O/results/Results_core98" ]; then
    echo "results exist: restarting with -b"
    apptainer exec --cleanenv --bind /bigdata:/bigdata "$SIF" orthofinder -b "$O/results/Results_core98" -t "$SLURM_CPUS_PER_TASK" -a 16
else
    apptainer exec --cleanenv --bind /bigdata:/bigdata "$SIF" orthofinder -f "$O/proteomes" -M msa -S diamond \
        -t "$SLURM_CPUS_PER_TASK" -a 16 -o "$O/results" -n core98
fi
echo "orthofinder done $(date -Is)"
if [ ! -d families ]; then
    /usr/bin/python3.12 "$REPO/scripts/make_families.py" --of results/Results_core98 --proteomes proteomes_orig --min "$MIN" --out families
fi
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
