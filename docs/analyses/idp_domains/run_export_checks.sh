#!/bin/bash
#SBATCH -p epyc,intel -N 1 -n 1 -c 32 --mem=240G -t 08:00:00 -J idp_export
#SBATCH -o /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains/docs/analyses/idp_domains/idp_export.%j.log
export BFD_DB=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/db/BFD.duckdb
export BFD_LABELS_DB=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/db/BFD_labels.duckdb
R=/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/.claude/worktrees/idp-domains
/usr/bin/python3.12 $R/docs/analyses/idp_domains/08_export_checks.py /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/idp_domains $R
