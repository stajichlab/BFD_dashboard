#!/usr/bin/env python3
"""Null controls for the TACTAAC-like branch-point candidate search (Phase 1, Q1).
Rule fixed BEFORE the first run: a phylum shows branch-point signal above the null only if its
real-window rate of 7-mers with <=1 mismatch to TACTAAC exceeds the HIGHEST of the three control rates
by at least 0.02 (absolute) in the phylum median over genomes. Otherwise: no support.
Input : introns_<name>.parquet (cut_introns.py), a genomes TSV (first column = genome).
Introns with length >= 132 only, so the real window and the 5' control window do not overlap.
Windows are 52 nt (7-mer start positions 0..45):
  real   = seq[-60:-8]
  rc     = same window of the reverse complement of the intron
  five   = seq[20:72] (5' side of the same intron)
  shuf   = real window with bases shuffled (mononucleotide composition kept)
Output: <outdir>/branchpoint_null_<name>_genome.tsv (per genome rates) and _pos.tsv (<=1 mismatch hits by
start position, per phylum-agnostic genome sum). Run with /usr/bin/python3.12.
"""
import argparse, os
import numpy as np, pyarrow.parquet as pq
ap = argparse.ArgumentParser()
ap.add_argument("--introns", required=True); ap.add_argument("--genomes", required=True)
ap.add_argument("--name", required=True); ap.add_argument("--outdir", required=True)
ap.add_argument("--max-per-genome", type=int, default=2000); ap.add_argument("--seed", type=int, default=1)
a = ap.parse_args()
KEEP = {l.split("\t")[0] for l in open(a.genomes).read().splitlines()[1:]}
rng = np.random.default_rng(a.seed)
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate("ACGT"): LUT[ord(c)] = i
MOT = np.array([LUT[ord(c)] for c in "TACTAAC"], np.uint8)
COMP = str.maketrans("ACGT", "TGCA")
def mm(win):  # win (n,52) uint8 -> (n,46) mismatches
    out = np.zeros((win.shape[0], 46), np.int8)
    for k in range(7): out += (win[:, k:k+46] != MOT[k]).astype(np.int8)
    return out
def enc(seqs): return np.frombuffer("".join(seqs).encode(), np.uint8).reshape(len(seqs), -1)
pf = pq.ParquetFile(a.introns)
buf = {}; seen = {}
for rg in range(pf.num_row_groups):
    t = pf.read_row_group(rg, columns=["genome", "seq"]).to_pydict()
    for g, s in zip(t["genome"], t["seq"]):
        if g not in KEEP or len(s) < 132 or "N" in s: continue
        if seen.get(g, 0) >= a.max_per_genome: continue
        seen[g] = seen.get(g, 0) + 1
        buf.setdefault(g, []).append(s)
rows = []; pos = []
for g, seqs in buf.items():
    seqs = [s.upper() for s in seqs]
    wins = {"real": [s[-60:-8] for s in seqs],
            "rc": [s.translate(COMP)[::-1][-60:-8] for s in seqs],
            "five": [s[20:72] for s in seqs]}
    wins["shuf"] = ["".join(rng.permutation(list(w))) for w in wins["real"]]
    r = {"genome": g, "n": len(seqs)}
    for k, w in wins.items():
        M = mm(LUT[enc(w)]); best = M.min(1)
        r[f"{k}_le2"] = float((best <= 2).mean()); r[f"{k}_le1"] = float((best <= 1).mean()); r[f"{k}_exact"] = float((best == 0).mean())
        if k in ("real", "five"):
            h = (M <= 1).sum(0)
            for i in range(46): pos.append((g, k, i, int(h[i])))
    rows.append(r)
os.makedirs(a.outdir, exist_ok=True)
cols = list(rows[0].keys())
with open(os.path.join(a.outdir, f"branchpoint_null_{a.name}_genome.tsv"), "w") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows: f.write("\t".join(str(round(v, 5)) if isinstance(v, float) else str(v) for v in (r[c] for c in cols)) + "\n")
with open(os.path.join(a.outdir, f"branchpoint_null_{a.name}_pos.tsv"), "w") as f:
    f.write("genome\twindow\tstart\thits_le1\n")
    for p in pos: f.write("\t".join(map(str, p)) + "\n")
print("genomes", len(rows))
