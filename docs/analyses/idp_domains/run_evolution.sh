#!/bin/bash
#SBATCH -p short -N 1 -n 1 -c 8 --mem=32G -t 02:00:00 -J idp_evol
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains/docs/analyses/idp_domains/idp_evol.%j.log
R=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains
export OMP_NUM_THREADS=8
/usr/bin/python3.12 $R/docs/analyses/idp_domains/05_evolution.py /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/idp_domains /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/resources/bfd_tree/v1_candidate $R/docs/quarto_summary/figures/idr
