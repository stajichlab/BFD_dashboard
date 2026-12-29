#!/usr/bin/env python3
"""IDR traits on the odb12 candidate reference tree: phylogenetic signal (Blomberg's K with permutation, Pagel's lambda by ML),
phylogenetic independent contrasts (PIC) between IDR traits and genome traits, and a circular tree with trait rings.
Usage: 05_evolution.py TABLEDIR TREEDIR OUTDIR   (TREEDIR = Fungi_BFD_runs/resources/bfd_tree/v1_candidate)
Tips: genus representatives and PASA second tips that have a genome_idr row; the 5 outgroups and the tips flagged low_occupancy
(occupancy < 0.5, tip_map.tsv) are removed because their placement is not reliable. Run with /usr/bin/python3.12."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from Bio import Phylo
from scipy.optimize import minimize_scalar
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.setrecursionlimit(100000)
T, TD, O = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True)
g = pd.read_parquet(T / "genome_idr.parquet").set_index("species_prefix")
tm = pd.read_csv(TD / "tip_map.tsv", sep="\t")
keep = set(tm[(tm.low_occupancy == 0) & (tm.outgroup == 0)].LOCUSTAG) & set(g.index)
tree = Phylo.read(TD / "bfd_tree_odb12.support.rooted_outgroup.nwk", "newick")
drop = [c for c in tree.get_terminals() if c.name not in keep]
for c in drop: tree.prune(c)
tips = [c.name for c in tree.get_terminals()]
print("tips kept", len(tips), "dropped", len(drop), flush=True)
for c in tree.find_clades():
    c.branch_length = max(c.branch_length or 0.0, 1e-6)
g = g.loc[tips]
g["log_n_prot"] = np.log10(g.n_prot); g["log_median_len"] = np.log10(g.median_len)
traits = {"pct_ge30": "% proteins IDR fraction >= 0.3", "mean_f_all0": "mean IDR fraction", "pct_no_pfam": "% proteins without Pfam",
          "log_n_prot": "log10 proteins", "gc_pct": "genome GC %", "log_median_len": "log10 median protein length"}

# --- covariance (shared root-to-tip path) by one tree traversal
idx = {n: i for i, n in enumerate(tips)}; n = len(tips)
depth = {tree.root: 0.0}
for c in tree.find_clades(order="preorder"):
    for ch in c.clades: depth[ch] = depth[c] + ch.branch_length
tipdepth = np.array([depth[c] for c in tree.get_terminals()])
C = np.zeros((n, n))
def fill(c):
    if c.is_terminal(): return [idx[c.name]]
    sets = [fill(ch) for ch in c.clades]
    for a in range(len(sets)):
        for b in range(a + 1, len(sets)):
            C[np.ix_(sets[a], sets[b])] = depth[c]; C[np.ix_(sets[b], sets[a])] = depth[c]
    return [i for s in sets for i in s]
fill(tree.root)
C[np.diag_indices(n)] = tipdepth
Ci = np.linalg.inv(C); one = np.ones(n)

def blomberg_k(x, perms=999, seed=1):
    a = (one @ Ci @ x) / (one @ Ci @ one); e = x - a
    obs = (e @ e / (e @ Ci @ e)) / ((np.trace(C) - n / (one @ Ci @ one)) / (n - 1))
    rng = np.random.default_rng(seed); cnt = 0
    for _ in range(perms):
        y = rng.permutation(x); ay = (one @ Ci @ y) / (one @ Ci @ one); ey = y - ay
        k = (ey @ ey / (ey @ Ci @ ey)) / ((np.trace(C) - n / (one @ Ci @ one)) / (n - 1))
        cnt += k >= obs
    return obs, (cnt + 1) / (perms + 1)

def lam_ll(l, x):
    Cl = C * l; Cl[np.diag_indices(n)] = np.diag(C)
    s, ld = np.linalg.slogdet(Cl); Cli = np.linalg.inv(Cl)
    a = (one @ Cli @ x) / (one @ Cli @ one); e = x - a; s2 = e @ Cli @ e / n
    return -0.5 * (n * np.log(2 * np.pi * s2) + ld + n)
def pagel_lambda(x):
    r = minimize_scalar(lambda l: -lam_ll(l, x), bounds=(0, 1), method="bounded")
    return r.x, 2 * (lam_ll(r.x, x) - lam_ll(0.0, x))

rows = []
for t, lab in traits.items():
    x = g[t].values.astype(float); ok = ~np.isnan(x)
    if ok.sum() < n: x = np.where(ok, x, np.nanmean(x))
    k, pk = blomberg_k(x); lam, lr = pagel_lambda(x)
    rows.append(dict(trait=t, label=lab, n=n, blomberg_K=k, K_perm_p=pk, pagel_lambda=lam, lambda_LR_vs_0=lr))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(O / "phylo_signal.tsv", sep="\t", index=False, float_format="%.5g")

# --- phylogenetic independent contrasts (Felsenstein 1985, multifurcations handled by sequential pairing)
def pics(tr_a, tr_b):
    va = dict(zip(tips, g[tr_a].values.astype(float))); vb = dict(zip(tips, g[tr_b].values.astype(float)))
    ca, cb = [], []
    def rec(c):
        if c.is_terminal(): return va[c.name], vb[c.name], c.branch_length
        kids = [rec(ch) for ch in c.clades]
        xa, xb, bl = kids[0]
        for ya, yb, bj in kids[1:]:
            v = bl + bj; ca.append((xa - ya) / np.sqrt(v)); cb.append((xb - yb) / np.sqrt(v))
            xa, xb = (xa * bj + ya * bl) / v, (xb * bj + yb * bl) / v; bl = bl * bj / v
        return xa, xb, bl + (c.branch_length if c is not tree.root else 0)
    rec(tree.root)
    ca, cb = np.array(ca), np.array(cb); s = np.sign(ca); s[s == 0] = 1
    ca, cb = ca * s, cb * s
    return float((ca * cb).sum() / np.sqrt((ca ** 2).sum() * (cb ** 2).sum())), len(ca), ca, cb
names = list(traits); res = []; M = np.full((len(names), len(names)), np.nan)
for i, a in enumerate(names):
    for j, b in enumerate(names):
        r, k, _, _ = pics(a, b); M[i, j] = r
        if i < j:
            raw = float(np.corrcoef(g[a].astype(float), g[b].astype(float))[0, 1])
            res.append(dict(trait_a=a, trait_b=b, pic_r=r, n_contrasts=k, tip_pearson_r=raw))
pd.DataFrame(res).to_csv(O / "pic_correlations.tsv", sep="\t", index=False, float_format="%.4f")
fig, ax = plt.subplots(figsize=(5.4, 4.6)); im = ax.imshow(M, cmap="BrBG_r", vmin=-1, vmax=1)
for i in range(len(names)):
    for j in range(len(names)): ax.text(j, i, f"{M[i,j]:.2f}", ha="center", va="center", fontsize=8)
ax.set_xticks(range(len(names))); ax.set_xticklabels([traits[k] for k in names], rotation=35, ha="right", fontsize=8)
ax.set_yticks(range(len(names))); ax.set_yticklabels([traits[k] for k in names], fontsize=8)
ax.set_title("Phylogenetic independent contrasts (correlation through the origin)", fontsize=9)
fig.colorbar(im, shrink=.7); fig.tight_layout(); fig.savefig(O / "E1_pic_matrix.png", dpi=200); plt.close(fig)

# --- circular tree with rings
leaves = tree.get_terminals(); ang = {c: 2 * np.pi * i / len(leaves) for i, c in enumerate(leaves)}
def place(c):
    if c.is_terminal(): return ang[c]
    a = [place(ch) for ch in c.clades]; ang[c] = (min(a) + max(a)) / 2; return ang[c]
place(tree.root)
maxd = tipdepth.max(); R0 = lambda d: 0.05 + 0.95 * (d / maxd)
fig = plt.figure(figsize=(9, 9)); ax = fig.add_subplot(111, projection="polar")
for c in tree.find_clades(order="preorder"):
    for ch in c.clades:
        ax.plot([ang[ch], ang[ch]], [R0(depth[c]), R0(depth[ch])], color="#898781", lw=.25)
    if c.clades:
        th = np.linspace(min(ang[ch] for ch in c.clades), max(ang[ch] for ch in c.clades), 20)
        ax.plot(th, [R0(depth[c])] * 20, color="#898781", lw=.25)
th = np.array([ang[c] for c in leaves]); w = 2 * np.pi / len(leaves)
ph = g.loc[[c.name for c in leaves], "PHYLUM"].values
order_ph = list(pd.Series(ph).value_counts().index); pcol = {p: plt.cm.tab20(i % 20) for i, p in enumerate(order_ph)}
ax.bar(th, 0.06, width=w * 1.05, bottom=1.02, color=[pcol[p] for p in ph], linewidth=0)
v = g.loc[[c.name for c in leaves], "pct_ge30"].values
ax.bar(th, 0.10, width=w * 1.05, bottom=1.09, color=plt.cm.viridis((v - 0) / 0.6), linewidth=0)
gcv = g.loc[[c.name for c in leaves], "gc_pct"].values
ax.bar(th, 0.10, width=w * 1.05, bottom=1.20, color=plt.cm.magma((gcv - 25) / 45), linewidth=0)
ax.set_axis_off(); ax.set_ylim(0, 1.32)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([0], [0], marker="s", ls="", color=c, label=p) for p, c in pcol.items()], fontsize=6, loc="upper left", bbox_to_anchor=(1.02, 1.0), title="rings, inner to outer:\nphylum; % proteins IDR >= 0.3\n(viridis 0-60%); GC % (magma 25-70)", title_fontsize=6, ncol=1)
fig.savefig(O / "E2_circular_tree.png", dpi=220, bbox_inches="tight"); plt.close(fig)
print("done", flush=True)
