#!/usr/bin/bash -l
#SBATCH -p short -c 16 --mem 32G --time 2:00:00 -J hhk08 -o logs/hhk/%x.%j.log
# Step 8: skani ANI of the Pb339 ONT assembly (FC3CA7AA) against Onygenales and Eurotiomycetes/outgroup references. Submit from the repo root.
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
PY=${PY:-/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/atlas_env/venv/bin/python}
SIF=/bigdata/stajichlab/shared/singularity_cache/skani_0.3.2--h79ce301_0.sif
: "${SCRATCH:?}"
module load apptainer
cd "$ROOT"
D=docs/analyses/hhk_drk1/data/ani
mkdir -p "$D"
$PY bin/hhk/08_ani_list.py --out "$D"
Q=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation/Paracoccidioides_brasiliensis_Pb339/predict_results/Paracoccidioides_brasiliensis_Pb339.scaffolds.fa.gz
cp "$Q" "$SCRATCH/query_FC3CA7AA.fa.gz"
echo "$SCRATCH/query_FC3CA7AA.fa.gz" > "$SCRATCH/query_list.txt"
# skani dist: columns Ref_file Query_file ANI Align_fraction_ref Align_fraction_query Ref_name Query_name
apptainer exec -B /bigdata -B "$SCRATCH" "$SIF" skani dist -q "$SCRATCH/query_FC3CA7AA.fa.gz" \
    --rl "$D/ref_list.txt" --min-af 15 -n 100000 -t 16 -o "$D/skani_FC3CA7AA.tsv"
wc -l "$D/skani_FC3CA7AA.tsv"
