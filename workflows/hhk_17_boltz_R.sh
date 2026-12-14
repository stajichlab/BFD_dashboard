#!/usr/bin/bash -l
#SBATCH -A exfab -p exfab --gres=gpu:ada6000:1 -c 8 --mem 48G --time 6:00:00 -o logs/hhk/%x.%j.log
# Step C: Boltz-2 homodimers for region R1 (N-term+HAMP) or R2 (HisKA+HATPase+RR). Usage: sbatch -J hhk17_R1 workflows/hhk_17_boltz_R.sh R1
set -uo pipefail
R=${1:?region R1 or R2}
cd /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
module load boltz/2.2.1
B=/opt/linux/rocky/8.x/x86_64/pkgs/boltz/2.2.1/env/bin
D=docs/analyses/hhk_drk1/data/step_c
$B/boltz predict $D/in_$R --out_dir $D/out_$R --use_msa_server --accelerator gpu --devices 1 \
  --diffusion_samples 3 --output_format pdb --cache $BOLTZ_CACHE
