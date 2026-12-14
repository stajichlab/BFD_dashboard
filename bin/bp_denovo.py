#!/usr/bin/env python3
"""De novo 3'-region motif search per phylum (does not assume TACTAAC). Run with /usr/bin/python3.12 from the repo root.
Input : introns_AB.parquet. Introns with len >= 132, at most 2000 per genome (first by file order after hash-sorted cut), Tier A+B genomes.
Windows: W3 = intron positions -60..-8 from the 3' end (52 nt). Controls: W5 = positions 21..72 from the 5' end (52 nt);
         RC = reverse complement of W3 (rate of kmer in RC window = rate of revcomp(kmer) in W3).
Statistic per genome and 6-mer: presence rate = fraction of introns with >= 1 occurrence in the window.
FIXED BEFORE RESULTS (2026-12-11): a 6-mer is a candidate in a phylum when, over genomes (>= 10 genomes in the phylum),
  median[ rate(W3) - max(rate(W5), rate(RC)) ] >= 0.02  AND  median[ rate(W3) ] >= 2 * median[ max(rate(W5), rate(RC)) ].
Report the top 8 by the difference. For each, the start position of the peak (nt from the 3' end) and the fraction of W3 hits within +/-2 of it.
Phyla with < 10 genomes are not analysed. The margins are my choice; no data justify them over other values.
This is a motif-enrichment result, not a branch-point call."""
import argparse, itertools, json, os
import numpy as np, pandas as pd, pyarrow.parquet as pq
ap = argparse.ArgumentParser(); ap.add_argument("--introns", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-08/cut/introns_AB.parquet")
ap.add_argument("--out", default="docs/intron_survey/2026-12-11/motifs"); ap.add_argument("--cap", type=int, default=2000); ap.add_argument("--k", type=int, default=6)
ap.add_argument("--limit-rowgroups", type=int, default=0)
ap.add_argument("--target", choices=["3p", "5p"], default="3p", help="3p: target = positions -60..-8, control = 21..72. 5p: introns >= 200 nt, target = positions 13..64 (after the 5' splice region), control = positions -112..-61 (3' side, before the branch-point window); the same RC control and the same rule")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); K = a.k; NK = 4 ** K
tier = pd.concat([pd.read_csv("docs/intron_survey/2026-12-08/tier_A.tsv", sep="\t"), pd.read_csv("docs/intron_survey/2026-12-08/tier_B_paired.tsv", sep="\t")]).drop_duplicates("LOCUSTAG")
phy = dict(zip(tier.LOCUSTAG, tier.PHYLUM))
lut = np.full(256, 4, np.int64)
for i, ch in enumerate("ACGT"): lut[ord(ch)] = i
def kcodes(win):
    X = lut[np.frombuffer("".join(win).encode(), np.uint8).reshape(len(win), -1)]; L = X.shape[1]; n = L - K + 1
    code = np.zeros((len(win), n), np.int64); bad = np.zeros((len(win), n), bool)
    for j in range(K): code = code * 4 + np.minimum(X[:, j:n + j], 3); bad |= X[:, j:n + j] > 3
    return np.where(bad, -1, code)
def presence(code):
    s = np.sort(code, axis=1); first = np.ones_like(s, bool); first[:, 1:] = s[:, 1:] != s[:, :-1]
    v = s[first & (s >= 0)]; return np.bincount(v, minlength=NK)
cnt = {}   # genome -> [n, p3[NK], p5[NK]]
pos = {}   # phylum -> counts[n_positions, NK] for W3
npos = 52 - K + 1
pf = pq.ParquetFile(a.introns); seen = {}
for rg in range(pf.num_row_groups if not a.limit_rowgroups else a.limit_rowgroups):
    t = pf.read_row_group(rg, columns=["genome", "seq", "len"]).to_pydict()
    byg = {}
    for g, s, L in zip(t["genome"], t["seq"], t["len"]):
        if L < (132 if a.target == "3p" else 200) or g not in phy: continue
        if seen.get(g, 0) >= a.cap: continue
        seen[g] = seen.get(g, 0) + 1; byg.setdefault(g, []).append(s)
    for g, seqs in byg.items():
        w3 = [s[-60:-8] for s in seqs] if a.target == "3p" else [s[12:64] for s in seqs]; w5 = [s[20:72] for s in seqs] if a.target == "3p" else [s[-112:-60] for s in seqs]
        c3 = kcodes(w3); c5 = kcodes(w5)
        e = cnt.setdefault(g, [0, np.zeros(NK, np.int64), np.zeros(NK, np.int64)])
        e[0] += len(seqs); e[1] += presence(c3); e[2] += presence(c5)
        P = pos.setdefault(phy[g], np.zeros((npos, NK), np.int64))
        for j in range(npos):
            col = c3[:, j]; col = col[col >= 0]; P[j] += np.bincount(col, minlength=NK)
print("genomes", len(cnt), "introns", sum(v[0] for v in cnt.values()), flush=True)
names = ["".join(p) for p in itertools.product("ACGT", repeat=K)]
comp = str.maketrans("ACGT", "TGCA"); rcidx = np.array([names.index(n.translate(comp)[::-1]) for n in names])
rows = []; res = {}
G = pd.DataFrame({"genome": list(cnt), "n": [cnt[g][0] for g in cnt], "phylum": [phy[g] for g in cnt]})
r3 = np.array([cnt[g][1] / cnt[g][0] for g in cnt]); r5 = np.array([cnt[g][2] / cnt[g][0] for g in cnt])
rrc = r3[:, rcidx]; ctl = np.maximum(r5, rrc)
out = []
for p, grp in G.groupby("phylum"):
    if len(grp) < 10: out.append(f"| {p} | {len(grp)} | not analysed (<10 genomes) | | | | |"); continue
    ix = grp.index.values; d = np.median(r3[ix] - ctl[ix], axis=0); m3 = np.median(r3[ix], axis=0); mc = np.median(ctl[ix], axis=0)
    cand = np.where((d >= 0.02) & (m3 >= 2 * mc))[0]; top = cand[np.argsort(-d[cand])][:8]
    P = pos[p]; res[p] = []
    for k in top:
        col = P[:, k]; pk = int(np.argmax(col)); lo, hi = max(0, pk - 2), min(npos, pk + 3)
        dist = (60 - pk) if a.target == '3p' else (13 + pk); res[p].append(dict(kmer=names[k], diff=float(d[k]), rate_W3=float(m3[k]), rate_ctl=float(mc[k]), peak_start_from_3prime=dist, frac_in_peak=float(col[lo:hi].sum() / col.sum())))
    if not len(top): out.append(f"| {p} | {len(grp)} | none passes the rule | | | | |")
    for r in res[p]:
        out.append(f"| {p} | {len(grp)} | {r['kmer']} | {r['rate_W3']:.3f} | {r['rate_ctl']:.3f} | {r['diff']:.3f} | {r['peak_start_from_3prime']}, {r['frac_in_peak']:.2f} |")
json.dump(res, open(f"{a.out}/bp_denovo_{a.target}_k{K}.json", "w"), indent=1)
open(f"{a.out}/bp_denovo_{a.target}_k{K}.md", "w").write("| phylum | genomes | 6-mer | median rate W3 | median rate control | difference | peak start (3p: nt from the 3' end; 5p: 1-based intron position), frac within +/-2 |\n|---|---|---|---|---|---|---|\n" + "\n".join(out) + "\n")
print("\n".join(out))
