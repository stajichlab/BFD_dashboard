#!/usr/bin/bash -l
#SBATCH -p epyc -c 8 --mem 16G --time 1:00:00 -J hhk21fs -o logs/hhk/%x.%j.log
# Step C: all-vs-all TM-align via foldseek on chain A of model_0. Usage: sbatch workflows/hhk_21_foldseek.sh R1|R2
set -uo pipefail
R=${1:?R1 or R2}
cd /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
module load foldseek/10-941cd33
D=docs/analyses/hhk_drk1/data/step_c
W=$SCRATCH/fs_$R; mkdir -p $W/pdb
for f in $D/out_$R/boltz_results_in_$R/predictions/*/*_model_0.pdb; do
  n=$(basename $f _model_0.pdb); grep -E '^ATOM' $f | awk 'substr($0,22,1)=="A"' > $W/pdb/${n%%__*}.pdb
done
foldseek easy-search $W/pdb $W/pdb $D/foldseek_$R.tsv $W/tmp --alignment-type 1 --exhaustive-search 1 -e inf --threads 8 \
  --format-output query,target,alntmscore,qtmscore,ttmscore,rmsd,alnlen,qlen,tlen
