#!/usr/bin/env python3
"""Phase 3 calibration: pick the secreted orthogroups to simulate under the null, and write the job chunk lists.

Phase 1 calibrated the site-model test on the species-tree set only (README step 10: every 20th gene, 123 genes,
simulated under M7 and re-tested; 0 of 123 reached p < 0.05). The secretome screen (README step 16d) uses the same
codeml scheme but a per-gene FastTree gene tree, and it has no calibration of its own, although its uncorrected
M7-M8 rate (11.5%) is the same as phase 1's (11.3%). This script selects the genes for that calibration.

Selection: every --every'th orthogroup with status ok in the secretome results, sorted by OG. The default (3) gives
about 110 of the 333 genes, the size used in phase 1. The choice is deterministic, so the list can be rebuilt.

Usage: 28_secretome_sim_list.py --results <secretome>/results/site_model_results.tsv.gz --out <secretome_sim dir> [--every 3] [--per-chunk 3]
Writes <out>/all.txt (one OG per line) and <out>/lists/chunk_000... for the array jobs.
"""
import argparse, gzip, os

ap = argparse.ArgumentParser()
ap.add_argument("--results", required=True, help="site_model_results.tsv.gz from 07_collect.py on the secretome dir")
ap.add_argument("--out", required=True, help="output directory for the simulated set")
ap.add_argument("--every", type=int, default=3)
ap.add_argument("--per-chunk", type=int, default=3, help="orthogroups per array task")
a = ap.parse_args()

op = gzip.open if a.results.endswith(".gz") else open
with op(a.results, "rt") as f:
    head = f.readline().rstrip("\n").split("\t")
    i_og, i_st = head.index("OG"), head.index("status")
    ogs = sorted({r[i_og] for r in (l.rstrip("\n").split("\t") for l in f if l.strip()) if r[i_st] == "ok"})

sel = ogs[::a.every]
os.makedirs(f"{a.out}/lists", exist_ok=True)
open(f"{a.out}/all.txt", "w").write("\n".join(sel) + "\n")
n = 0
for n, i in enumerate(range(0, len(sel), a.per_chunk)):
    open(f"{a.out}/lists/chunk_{n:03d}", "w").write("\n".join(sel[i:i + a.per_chunk]) + "\n")
print(f"{len(ogs)} orthogroups with status ok; {len(sel)} selected (every {a.every}); {n + 1} chunks of up to {a.per_chunk}")
print(f"submit: sbatch --array=0-{n} workflows/selscan_30_array_secretome_sim.sh")
