#!/usr/bin/env python3
"""Figures and summary tables from the 01_build_tables.py output. Usage: 02_figures.py TABLEDIR OUTDIR (run with /usr/bin/python3.12)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
T = Path(sys.argv[1]); O = Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
INK, GRID, BLUE, ORANGE, PURPLE = "#0b0b0b", "#e1e0d9", "#2a78d6", "#e69f00", "#cc79a7"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#c3c2b7", "axes.spines.top": False, "axes.spines.right": False})
g = pd.read_parquet(T / "genome_idr.parquet")
reps = g[g.is_genus_rep.fillna(False)].copy()
print("genomes", len(g), "genus reps", len(reps))

def summarize(df, level, minn):
    cols = ["pct_row", "pct_ge30", "pct_ge50", "mean_f_all0", "pct_no_pfam", "pct_disordered_no_pfam", "segs_per_prot", "mean_seg_len", "median_len"]
    d = df.dropna(subset=[level]).groupby(level).agg(n_genomes=("species_prefix", "size"), **{c: (c, "median") for c in cols}).reset_index()
    d = d[d.n_genomes >= minn].sort_values("pct_ge30", ascending=False)
    d.to_csv(O / f"summary_by_{level}.tsv", sep="\t", index=False, float_format="%.4f")
    return d
sp = summarize(reps, "PHYLUM", 2); sc = summarize(reps, "CLASS", 8)
summarize(reps, "SUBPHYLUM", 4)

# F1: per-genome share of proteins with IDR fraction >= 0.3, by phylum (genus representatives)
ph = sp[sp.n_genomes >= 5].PHYLUM.tolist()
fig, ax = plt.subplots(figsize=(7, 4.2))
data = [reps[reps.PHYLUM == p].pct_ge30.values * 100 for p in ph]
ax.boxplot(data, vert=False, whis=(5, 95), showfliers=False, medianprops=dict(color=INK), boxprops=dict(color="#898781"))
for k, d in enumerate(data, 1):
    ax.scatter(d, np.random.default_rng(1).normal(k, 0.07, len(d)), s=4, color=BLUE, alpha=.35, linewidths=0)
ax.set_yticks(range(1, len(ph) + 1)); ax.set_yticklabels([f"{p} (n={len(d)})" for p, d in zip(ph, data)])
ax.set_xlabel("% of proteins with predicted IDR fraction >= 0.3 (one genome per genus)"); ax.invert_yaxis(); ax.grid(axis="x", color=GRID)
fig.tight_layout(); fig.savefig(O / "F1_pct_idr_by_phylum.png", dpi=200); plt.close(fig)

# F2: class heatmap of five IDR measures (class medians, z-scored per column for colour)
m = ["pct_row", "pct_ge30", "pct_ge50", "mean_f_all0", "pct_disordered_no_pfam"]
lab = ["% proteins with an IDR row", "% with fraction >= 0.3", "% with fraction >= 0.5", "mean fraction (no row = 0)", "% disordered (>=0.5), no Pfam"]
h = sc.sort_values("pct_ge30", ascending=False)
z = (h[m] - h[m].mean()) / h[m].std()
fig, ax = plt.subplots(figsize=(7.2, 0.24 * len(h) + 1.6))
im = ax.imshow(z.values, cmap="BrBG_r", vmin=-2.5, vmax=2.5, aspect="auto")
for i in range(len(h)):
    for j, c in enumerate(m):
        v = h.iloc[i][c]; ax.text(j, i, f"{v*100:.0f}" if c != "mean_f_all0" else f"{v:.2f}", ha="center", va="center", fontsize=7)
ax.set_xticks(range(len(m))); ax.set_xticklabels(lab, rotation=30, ha="right"); ax.set_yticks(range(len(h)))
ax.set_yticklabels([f"{c} (n={n})" for c, n in zip(h.CLASS, h.n_genomes)])
ax.set_title("Class medians over genus representatives (colour = z-score per column)", fontsize=9)
fig.tight_layout(); fig.savefig(O / "F2_class_heatmap.png", dpi=200); plt.close(fig)

# F3: within length bin, share with IDR fraction >= 0.3 by phylum
lb = pd.read_parquet(T / "genome_len_bin.parquet").merge(reps[["species_prefix", "PHYLUM"]], on="species_prefix")
fig, axes = plt.subplots(1, 4, figsize=(10, 3.6), sharey=True)
for ax, (b, d) in zip(axes, lb.groupby("lbin")):
    q = d[d.PHYLUM.isin(ph)].groupby("PHYLUM").pct_ge30.median().reindex(ph) * 100
    ax.barh(range(len(ph)), q.values, color=BLUE); ax.set_title(b[2:] + " aa"); ax.grid(axis="x", color=GRID)
axes[0].set_yticks(range(len(ph))); axes[0].set_yticklabels(ph); axes[0].invert_yaxis()
fig.supxlabel("median % of proteins with IDR fraction >= 0.3, per length bin"); fig.tight_layout()
fig.savefig(O / "F3_pct_idr_by_length_bin.png", dpi=200); plt.close(fig)

# F4: Pfam families most enriched / depleted for disorder (length-bin-adjusted excess of the IDR fraction)
pf = pd.read_parquet(T / "pfam_idr.parquet")
pf = pf[(pf.n_prot >= 500) & (pf.n_genomes >= 100)].copy()
pf.sort_values("excess_f", ascending=False).to_csv(O / "pfam_idr_ranked.tsv", sep="\t", index=False, float_format="%.4f")
top, bot = pf.nlargest(25, "excess_f"), pf.nsmallest(25, "excess_f")
fig, axes = plt.subplots(1, 2, figsize=(10, 6))
for ax, d, col, t in ((axes[0], top, ORANGE, "Most disordered families"), (axes[1], bot, PURPLE, "Least disordered families")):
    d = d.iloc[::-1]; ax.barh(range(len(d)), d.excess_f, color=col)
    ax.set_yticks(range(len(d))); ax.set_yticklabels([f"{a} {n}" for a, n in zip(d.acc, d.pname)], fontsize=7); ax.set_title(t)
    ax.set_xlabel("IDR fraction minus length-bin baseline"); ax.grid(axis="x", color=GRID)
fig.tight_layout(); fig.savefig(O / "F4_pfam_disorder_excess.png", dpi=200); plt.close(fig)

# F5: abundance vs disorder of Pfam families, and the domain's own overlap with IDRs
fig, ax = plt.subplots(figsize=(6, 4.4))
ax.scatter(pf.n_prot, pf.excess_f, s=6, color=BLUE, alpha=.4, linewidths=0); ax.set_xscale("log")
ax.set_xlabel("proteins with the family (genus representatives)"); ax.set_ylabel("IDR fraction excess (length-bin adjusted)"); ax.axhline(0, color="#898781", lw=.6)
fig.tight_layout(); fig.savefig(O / "F5_pfam_abundance_vs_excess.png", dpi=200); plt.close(fig)
d = pf.nlargest(25, "dom_frac_in_idr")[["acc", "pname", "n_prot", "dom_frac_in_idr", "excess_f"]]
d.to_csv(O / "pfam_domains_inside_idr_top.tsv", sep="\t", index=False, float_format="%.4f")
print(sp.round(3).to_string()); print(d.head(10).to_string())
