#!/usr/bin/env python3
"""Phase 1 step 5c: trim ragged alignment ends for the re-test of candidate hits.
Why (README step 8): in the interim screen, 54% of the BEB sites in genes with q < 0.05 lay within 20 codons of an alignment end
(9.6% expected if sites were spread evenly), and in 18 of 40 genes with BEB sites all sites were at the ends. Ragged ends come from
differences in gene-model start/stop and from poorly aligned termini.
Rule (fixed before looking at the re-test results): from each end, remove codon columns until the first window of W=10 consecutive columns where
  (a) >= 80% of the sequences have a residue in every column of the window, and
  (b) the mean frequency of the most common amino acid (among non-gap sequences) is >= 0.60.
Genes where no such window exists, or that keep < 150 codons, are dropped.
Input: <ony>/ony30/aln/<OG>.{codon.phy,names}, a list of OGs.  Output: <out>/aln/<OG>.codon.phy, .names, .trim (codons removed at the start and end).
"""
import argparse, os
from collections import Counter
CODON = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                 "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
W, GAPMIN, FREQMIN, MINCOD = 10, 0.80, 0.60, 150
ap = argparse.ArgumentParser(); ap.add_argument("--src", required=True); ap.add_argument("--ogs", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); os.makedirs(f"{a.out}/aln", exist_ok=True)
stats = []
for og in [l.strip() for l in open(a.ogs) if l.strip()]:
    L = open(f"{a.src}/aln/{og}.codon.phy").read().split("\n")
    n, nt = map(int, L[0].split()); seq = {}
    for x in L[1:]:
        if x.strip(): k, s = x.split(None, 1); seq[k] = s.strip()
    keys = list(seq); nc = nt // 3
    aa = {k: [CODON.get(seq[k][3 * j:3 * j + 3], "-") if seq[k][3 * j:3 * j + 3] != "---" else "-" for j in range(nc)] for k in keys}
    pres = [sum(aa[k][j] != "-" for k in keys) / n for j in range(nc)]
    top = []
    for j in range(nc):
        c = Counter(aa[k][j] for k in keys if aa[k][j] != "-")
        tot = sum(c.values()); top.append(c.most_common(1)[0][1] / tot if tot else 0)
    good = [all(pres[j + i] >= GAPMIN for i in range(W)) and sum(top[j:j + W]) / W >= FREQMIN for j in range(nc - W + 1)]
    if not any(good): stats.append((og, nc, "", "", "fail: no anchor window")); continue
    s = good.index(True); e = nc - W - good[::-1].index(True) + W     # exclusive end
    if e - s < MINCOD: stats.append((og, nc, s, nc - e, "fail: < 150 codons after trim")); continue
    with open(f"{a.out}/aln/{og}.codon.phy", "w") as g:
        g.write(f" {n} {3 * (e - s)}\n")
        for k in keys: g.write(f"{k}  {seq[k][3 * s:3 * e]}\n")
    os.system(f"cp {a.src}/aln/{og}.names {a.out}/aln/{og}.names")
    open(f"{a.out}/aln/{og}.trim", "w").write(f"{s}\t{nc - e}\n")
    stats.append((og, nc, s, nc - e, "ok"))
with open(f"{a.out}/trim_stats.tsv", "a") as g:
    for r in stats: g.write("\t".join(map(str, r)) + "\n")
print(len(stats), "genes;", sum(1 for r in stats if r[4] == "ok"), "ok")
