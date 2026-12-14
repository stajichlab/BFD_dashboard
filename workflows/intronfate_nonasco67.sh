#!/usr/bin/env bash
# Non-Ascomycota families from the existing core-98 OrthoFinder results (67 genomes, MIN=17), MAFFT, intronfate.
# No new OrthoFinder run. Plan: docs/orthology/intronfate_plan.md (addendum 2026-12-13).
#SBATCH --job-name=if_nonasco67
#SBATCH --partition=epyc
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core98/nonasco67/if_nonasco67_%j.log

set -euo pipefail
module load apptainer
B=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/core98
O=$B/nonasco67
SIF=/rhome/jstajich/projects/containers/orthofinder_container/orthofinder-3.2.sif
IF=/rhome/jstajich/cargo_tgt_tol/release/intronfate
REPO=/bigdata/stajichlab/jstajich/projects/intronfate_main
D=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/docs/orthology
MIN=17
cd "$O"
echo "start $(date -Is) on $(hostname)"
/usr/bin/python3.12 - <<'PY'
import csv
from Bio import Phylo
D = "/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/docs/orthology"
keep = {r["LOCUSTAG"] for r in csv.DictReader(open(f"{D}/core_set_nonasco.tsv"), delimiter="\t")}
t = Phylo.read(f"{D}/core98_candidate_pruned.nwk", "newick")
for tip in [x for x in t.get_terminals() if x.name not in keep]:
    t.prune(tip)
Phylo.write(t, f"{D}/nonasco67_candidate_pruned.nwk", "newick")
print("tips", len(t.get_terminals()), "root children", [len(c.get_terminals()) for c in t.root.clades])
PY
if [ ! -d families ]; then
    /usr/bin/python3.12 /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/bin/orthology/make_families_subset.py --of "$B/results/Results_core98" --proteomes "$B/proteomes_orig" --species-list "$D/core_set_nonasco.tsv" --min "$MIN" --out families
fi
cat families/summary.tsv
for T in B_partial C_hog; do
    apptainer exec --cleanenv --bind /bigdata:/bigdata "$SIF" bash "$REPO/scripts/align_families.sh" \
        "families/$T/families" "alignments/$T" "$SLURM_CPUS_PER_TASK"
    echo "aligned $T $(date -Is)"
    "$IF" -v analyze \
        --gff-dir genomes --gff-ext gff \
        --proteins-dir genomes --proteins-ext protein.faa \
        --msa-dir "alignments/$T" --msa-ext aln.fasta \
        --taxon-map "families/$T/taxon_map.tsv" \
        -t "$D/nonasco67_candidate_pruned.nwk" -m dollo,mp,counts \
        --combine --combined-only -o "results_intronfate/$T"
    echo "intronfate $T done $(date -Is)"
done
echo "end $(date -Is)"
