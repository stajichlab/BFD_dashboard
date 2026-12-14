#!/usr/bin/bash -l
#SBATCH -A exfab -p exfab --gres=gpu:ada6000:1 -c 8 --mem 48G --time 2:00:00 -J hhk15boltz -o logs/hhk/%x.%j.log
# Step C test: Boltz-2 homodimer of N-terminal segment + HAMP array; MSAs from the ColabFold server (checks compute-node internet).
set -uo pipefail
cd /bigdata/stajichlab/shared/projects/BFD/BFD_dashboard
module load boltz/2.2.1
B=/opt/linux/rocky/8.x/x86_64/pkgs/boltz/2.2.1/env/bin
D=docs/analyses/hhk_drk1/data/step_c
$B/boltz predict $D/in --out_dir $D/out --use_msa_server --accelerator gpu --devices 1 \
  --diffusion_samples 3 --output_format pdb --cache $BOLTZ_CACHE
