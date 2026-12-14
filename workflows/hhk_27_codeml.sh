#!/usr/bin/bash -l
#SBATCH -p epyc,intel -c 8 --mem 32G --time 8:00:00 -J hhk27codeml -o logs/hhk/%x.%j.log
# Step C-8: codeml on the codon alignment of the dense Onygenales + Eurotiales subset (bin/hhk/22_dnds_prep.py).
#  M0 (one omega); two-ratio (model 2, NSsites 0) for foreground = Ajellomycetaceae(dimorphic genera) clades, Coccidioides, Arthrodermataceae (non-dimorphic control);
#  branch-site model A (model 2, NSsites 2), null (omega2=1) vs alternative, foreground = stem branches of the same clades. Regions: full alignment and N-terminal segment.
set -uo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
module load paml/4.10.10
D=$PWD/docs/analyses/hhk_drk1/data/dnds
W=${SCRATCH:?}/codeml; mkdir -p $W; : > $W/jobs.txt
mk() { # name aln tree model nssites fix
  d=$W/$1; mkdir -p $d
  cat > $d/c.ctl <<CTL
seqfile = $2
treefile = $3
outfile = out.txt
noisy = 0
verbose = 0
runmode = 0
seqtype = 1
CodonFreq = 2
clock = 0
model = $4
NSsites = $5
icode = 0
fix_kappa = 0
kappa = 2
fix_omega = $6
omega = $7
cleandata = 0
getSE = 0
RateAncestor = 0
CTL
  echo "cd $d && codeml c.ctl > log.txt 2>&1" >> $W/jobs.txt
}
for R in full nterm; do
  A=$D/aln_$R.phy
  mk M0_$R $A $D/tree_plain.nwk 0 0 0 0.4
  for H in ajello cocci arthro; do
    mk tworatio_${H}_$R $A $D/tree_${H}_clade.nwk 2 0 0 0.4
    mk bsA_alt_${H}_$R  $A $D/tree_${H}_stem.nwk 2 2 0 1.5
    mk bsA_null_${H}_$R $A $D/tree_${H}_stem.nwk 2 2 1 1
  done
done
wc -l $W/jobs.txt
xargs -P ${SLURM_CPUS_PER_TASK:-8} -I{} bash -c '{}' < $W/jobs.txt
mkdir -p $D/codeml_out
for d in $W/*/; do n=$(basename $d); [ -f $d/out.txt ] && cp $d/out.txt $D/codeml_out/$n.out.txt; cp $d/log.txt $D/codeml_out/$n.log.txt 2>/dev/null; done
echo finished
