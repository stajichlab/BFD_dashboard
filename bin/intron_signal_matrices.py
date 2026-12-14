#!/usr/bin/env python3
"""Splice-site and branch-point candidate matrices per genome (Phase 1, Q1).
Input : introns_<name>.parquet from cut_introns.py (strand-corrected sequence, intron 5'->3').
Output (parquet): <outdir>/signal_<name>_pwm.parquet     genome, region ('5ss','3ss'), pos, base, n
                  <outdir>/signal_<name>_bp.parquet      genome, kmer (7-mer, best match to TACTAAC), n, and
                  <outdir>/signal_<name>_bp_dist.parquet genome, dist (nt from 3' end of the 7-mer start), n
5ss region: intron positions 1..12 (GT is positions 1-2). 3ss region: last 30 nt (AG are the last 2 positions).
Branch-point candidate: for introns with len >= 60, the 7-mer with the fewest mismatches (<=2) to the yeast
motif TACTAAC in the window [-60,-8] from the 3' end (ties: the one closest to the 3' end). This is a candidate
only; fungal branch points differ (it is the consensus for S. cerevisiae). Report as candidate, not as a call.
Run with /usr/bin/python3.12.
"""
import argparse, os
import numpy as np, pyarrow as pa, pyarrow.parquet as pq
ap = argparse.ArgumentParser(); ap.add_argument("--introns", required=True); ap.add_argument("--name", required=True)
ap.add_argument("--outdir", required=True); ap.add_argument("--genomes", default=""); ap.add_argument("--max-per-genome", type=int, default=0)
a = ap.parse_args()
KEEP = {l.split("\t")[0] for l in open(a.genomes).read().splitlines()[1:]} if a.genomes else None
SEEN = {}
BASES = "ACGT"; IDX = {c: i for i, c in enumerate(BASES)}
MOTIF = "TACTAAC"
def best_bp(seq):
    w = seq[-60:-8] if len(seq) >= 60 else ""
    best = None
    for i in range(len(w) - 6):
        k = w[i:i+7]; mm = sum(x != y for x, y in zip(k, MOTIF))
        if mm <= 2 and (best is None or mm <= best[0]): best = (mm, k, 60 - i)
    return best
pf = pq.ParquetFile(a.introns)
pwm = {}; bpk = {}; bpd = {}
for rg in range(pf.num_row_groups):
    t = pf.read_row_group(rg, columns=["genome", "seq"]).to_pydict()
    for g, s in zip(t["genome"], t["seq"]):
        if KEEP is not None and g not in KEEP: continue
        if a.max_per_genome:
            SEEN[g] = SEEN.get(g, 0) + 1
            if SEEN[g] > a.max_per_genome: continue
        if len(s) < 12: continue
        P = pwm.setdefault(g, {"5ss": np.zeros((12, 4), np.int64), "3ss": np.zeros((30, 4), np.int64)})
        for j in range(12):
            b = IDX.get(s[j]); 
            if b is not None: P["5ss"][j, b] += 1
        tail = s[-30:] if len(s) >= 30 else None
        if tail:
            for j in range(30):
                b = IDX.get(tail[j])
                if b is not None: P["3ss"][j, b] += 1
        if len(s) >= 60:
            r = best_bp(s)
            if r: bpk.setdefault(g, {}).setdefault(r[1], 0); bpk[g][r[1]] += 1; bpd.setdefault(g, {}).setdefault(r[2], 0); bpd[g][r[2]] += 1
rows = [(g, reg, j, BASES[b], int(M[j, b])) for g, d in pwm.items() for reg, M in d.items() for j in range(M.shape[0]) for b in range(4)]
pq.write_table(pa.table(dict(zip(["genome", "region", "pos", "base", "n"], zip(*rows)))), os.path.join(a.outdir, f"signal_{a.name}_pwm.parquet"), compression="zstd")
r2 = [(g, k, n) for g, d in bpk.items() for k, n in d.items()]
pq.write_table(pa.table(dict(zip(["genome", "kmer", "n"], zip(*r2)))), os.path.join(a.outdir, f"signal_{a.name}_bp.parquet"), compression="zstd")
r3 = [(g, k, n) for g, d in bpd.items() for k, n in d.items()]
pq.write_table(pa.table(dict(zip(["genome", "dist", "n"], zip(*r3)))), os.path.join(a.outdir, f"signal_{a.name}_bp_dist.parquet"), compression="zstd")
print("genomes", len(pwm))
