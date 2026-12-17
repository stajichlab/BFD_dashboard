#!/bin/bash
#SBATCH -p epyc,intel -N 1 -n 1 -c 32 --mem=128G -t 08:00:00 -J idp_lowcomp
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains/docs/analyses/idp_domains/idp_lowcomp.%j.log
# Check D (low complexity and homorepeats in IDRs).
module load singularity
R=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains
A=$R/docs/analyses/idp_domains
D=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/idp_domains
O=$R/docs/analyses/idp_domains/results/checks
T=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/resources/bfd_tree/v1_candidate
mkdir -p $O
/usr/bin/python3.12 $A/13_lowcomplexity.py $D $D
