#!/bin/bash
#SBATCH -p epyc,intel -N 1 -n 1 -c 32 --mem=128G -t 08:00:00 -J idp_checks
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains/docs/analyses/idp_domains/idp_checks.%j.log
# Runs checks A, B, C, D, E (CHECKS_DESIGN.md) on the exported tables. Each step logs separately; a failed step does not stop the others.
module load singularity
R=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains
A=$R/docs/analyses/idp_domains
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/idp_domains
O=$R/docs/analyses/idp_domains/results/checks
T=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/resources/bfd_tree/v1_candidate
mkdir -p $O
for s in "09_audit.py $D $O" "10_introns_idr.py $D $D" "11_paralogs.py $D $O" "12_tf_pic.py $D $T $O"; do
  echo "=== $s"; /usr/bin/python3.12 $A/$s || echo "FAILED: $s"
done
