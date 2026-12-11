#!/usr/bin/bash -l
#SBATCH -p short -c 16 --mem 32G --time 2:00:00 -J hhk08b -o logs/hhk/%x.%j.log
# Step 8b: positive control (Illumina Pb339, F3B6EEF3) and a more sensitive skani run (--slow, --min-af 5) for the ONT assembly FC3CA7AA.
set -euo pipefail
ROOT=${ROOT:-${SLURM_SUBMIT_DIR:?submit from the repo root or set ROOT}}
SIF=/bigdata/stajichlab/shared/singularity_cache/skani_0.3.2--h79ce301_0.sif
G=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation
ONT=$G/Paracoccidioides_brasiliensis_Pb339/predict_results/Paracoccidioides_brasiliensis_Pb339.scaffolds.fa.gz
ILL=$G/Paracoccidioides_restrepoana_Pb339/predict_results/Paracoccidioides_restrepoana_Pb339.scaffolds.fa.gz
: "${SCRATCH:?}"
module load apptainer
cd "$ROOT"
D=docs/analyses/hhk_drk1/data/ani
sk() { apptainer exec -B /bigdata -B "$SCRATCH" "$SIF" skani "$@"; }
# control: Illumina Pb339 against the same references (default settings)
sk dist -q "$ILL" --rl "$D/ref_list.txt" --min-af 15 -n 100000 -t 16 -o "$D/skani_F3B6EEF3_control.tsv"
# ONT, sensitive settings
sk dist --slow -q "$ONT" --rl "$D/ref_list.txt" --min-af 5 -n 100000 -t 16 -o "$D/skani_FC3CA7AA_slow.tsv"
# ONT vs the Illumina assembly of the same strain
sk dist --slow -q "$ONT" -r "$ILL" --min-af 1 -o "$D/skani_FC3CA7AA_vs_F3B6EEF3.tsv"
wc -l "$D"/skani_*.tsv
