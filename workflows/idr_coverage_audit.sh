#!/usr/bin/bash -l
#SBATCH -p epyc -c 8 --mem 48G -t 4:00:00 -J idr_audit -o idr_audit.%j.log
cd /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/idr_freeze
/usr/bin/python3.12 idr_coverage_audit.py --count-rows --out $PWD/audit_$(date +%F)
