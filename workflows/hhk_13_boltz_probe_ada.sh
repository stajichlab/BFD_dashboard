#!/usr/bin/bash -l
#SBATCH -A exfab -p exfab --gres=gpu:ada6000:1 -c 8 --mem 32G --time 0:30:00 -J hhk13pada -o logs/hhk/%x.%j.log
# Probe: does the Boltz 2.2.1 module run on an a100? Prints the torch build, GPU, and the boltz predict options.
set -uo pipefail
module load boltz/2.2.1
B=/opt/linux/rocky/8.x/x86_64/pkgs/boltz/2.2.1/env/bin
nvidia-smi --query-gpu=name,compute_cap --format=csv
$B/python -c "import torch;print('torch',torch.__version__,'cuda',torch.version.cuda,torch.cuda.get_arch_list(),'gpu ok',torch.cuda.is_available())"
$B/python -m boltz.main predict --help 2>&1 | grep -E "msa|affinity|accelerator|devices|cache|override|recycling|sampling|diffusion|use_potentials|output_format" | cut -c1-170
echo BOLTZ_CACHE=$BOLTZ_CACHE; ls $BOLTZ_CACHE
