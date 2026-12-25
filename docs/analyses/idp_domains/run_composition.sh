#!/bin/bash
#SBATCH -p epyc,intel -N 1 -n 1 -c 32 --mem=120G -t 06:00:00 -J idp_comp
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains/docs/analyses/idp_domains/idp_comp.%j.log
R=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains
/usr/bin/python3.12 $R/docs/analyses/idp_domains/04_composition.py /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/idp_domains $R
