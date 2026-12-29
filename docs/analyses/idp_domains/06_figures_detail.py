#!/usr/bin/env python3
"""Figures and tables for IDR placement, Pfam association by IDR-fraction bin, domain context and composition.
Usage: 06_figures_detail.py DATADIR OUTDIR (DATADIR = output of 03_build_detail.py, 04_composition.py; also genome_idr.parquet). Run with /usr/bin/python3.12."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
D, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
INK, GRID, BLUE, ORANGE, PURPLE, GREEN = "#0b0b0b", "#e1e0d9", "#2a78d6", "#e69f00", "#cc79a7", "#008300"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#c3c2b7", "axes.spines.top": False, "axes.spines.right": False})
gi = pd.read_parquet(D / "genome_idr.parquet")
reps = gi[gi.is_genus_rep.fillna(False)][["species_prefix", "PHYLUM", "CLASS"]]
phyla = reps.PHYLUM.value_counts(); ph = phyla[phyla >= 5].index.tolist()
FB = ["no IDR row"] + [f"{a/10:.1f}-{(a+1)/10:.1f}" for a in range(10)]

# ---------- placement
sp = pd.read_parquet(D / "seg_placement.parquet").merge(reps, on="species_prefix")
share = sp.groupby(["PHYLUM", "region"]).residues.sum().unstack().loc[ph]
share = share.div(share.sum(1), axis=0)[["N-terminal", "internal", "C-terminal", "whole"]]
cnt = sp.groupby(["PHYLUM", "region"]).n_seg.sum().unstack().loc[ph]; cnt = cnt.div(cnt.sum(1), axis=0)[["N-terminal", "internal", "C-terminal", "whole"]]
share.to_csv(O / "placement_residue_share_by_phylum.tsv", sep="\t", float_format="%.4f"); cnt.to_csv(O / "placement_segment_share_by_phylum.tsv", sep="\t", float_format="%.4f")
fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, d, t in ((axes[0], cnt, "share of IDR segments"), (axes[1], share, "share of IDR residues")):
    left = np.zeros(len(d))
    for c, col in zip(d.columns, [BLUE, "#898781", ORANGE, PURPLE]):
        ax.barh(range(len(d)), d[c], left=left, color=col, label=c); left += d[c].values
    ax.set_title(t); ax.invert_yaxis()
axes[0].set_yticks(range(len(ph))); axes[0].set_yticklabels(ph); axes[1].legend(fontsize=7, ncol=2, loc="lower right")
fig.suptitle("Where IDR segments lie (N-terminal: starts within 10 aa of the start; C-terminal: ends within 9 aa of the end; whole: >= 90% of the protein)", fontsize=8)
fig.tight_layout(); fig.savefig(O / "P1_placement_by_phylum.png", dpi=200); plt.close(fig)

ph_hist = pd.read_parquet(D / "seg_pos_hist.parquet").merge(reps, on="species_prefix")
fig, ax = plt.subplots(figsize=(7, 4)); xs = (np.arange(20) + .5) / 20
for p, col in zip(ph[:7], [BLUE, ORANGE, PURPLE, GREEN, "#56b4e9", "#d55e00", "#999999"]):
    h = ph_hist[ph_hist.PHYLUM == p].groupby("pbin").residues.sum().reindex(range(20), fill_value=0); ax.plot(xs, h / h.sum() * 20, color=col, label=p)
ax.axhline(1, color="#898781", lw=.5); ax.set_xlabel("relative position of the segment midpoint (0 = N terminus)"); ax.set_ylabel("IDR residues, relative to uniform"); ax.legend(fontsize=7); ax.grid(color=GRID)
fig.tight_layout(); fig.savefig(O / "P2_position_profile.png", dpi=200); plt.close(fig)

sl = pd.read_parquet(D / "seg_len_hist.parquet").merge(reps, on="species_prefix")
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for p, col in zip(ph[:7], [BLUE, ORANGE, PURPLE, GREEN, "#56b4e9", "#d55e00", "#999999"]):
    h = sl[sl.PHYLUM == p].groupby("lbin2").n_seg.sum(); h = h.reindex(range(0, 13), fill_value=0); ax.plot(2.0 ** h.index, h / h.sum(), color=col, label=p)
ax.set_xscale("log", base=2); ax.set_xlabel("segment length (aa, log2 bins)"); ax.set_ylabel("share of segments"); ax.legend(fontsize=7); ax.grid(color=GRID)
fig.tight_layout(); fig.savefig(O / "P3_segment_length.png", dpi=200); plt.close(fig)

# ---------- Pfam by IDR-fraction bin (sweep)
pf = pd.read_parquet(D / "pfam_fbin.parquet"); tot = pd.read_parquet(D / "fbin_totals.parquet")
share_b = tot.pivot(index="lbin", columns="fbin", values="n").fillna(0); share_b = share_b.div(share_b.sum(1), axis=0)  # P(fbin | length bin)
rows = []
for acc, d in pf.groupby("acc"):
    nl = d.groupby("lbin").n.sum(); n = nl.sum()
    if n < 1000 and acc != "NO_PFAM": continue
    exp = (share_b.loc[nl.index].mul(nl, axis=0)).sum()           # expected count per fbin given the family's length mix
    obs = d.groupby("fbin").n.sum().reindex(range(11), fill_value=0)
    for b in range(11):
        e = exp[b]; o = obs[b]; z = (o - e) / np.sqrt(max(e * (1 - e / n), 1e-9))
        rows.append((acc, d.pname.iloc[0], b, n, o, e, np.log2((o + 1) / (e + 1)), z))
e = pd.DataFrame(rows, columns=["acc", "pname", "fbin", "n_family", "obs", "exp", "log2_obs_exp", "z"])
e["p"] = 2 * norm.sf(np.abs(e.z))
m = len(e); order = e.p.rank(method="first"); e["q"] = np.minimum(1, e.p * m / order)  # BH (not monotone-enforced; ranking use only)
e.to_csv(O / "pfam_enrichment_by_fbin.tsv", sep="\t", index=False, float_format="%.5g")
top = []
for b in range(11):
    x = e[(e.fbin == b) & (e.acc != "NO_PFAM") & (e.obs >= 30) & (e.q < 0.01) & (e.log2_obs_exp > 0)].nlargest(10, "log2_obs_exp"); top.append(x)
pd.concat(top).to_csv(O / "pfam_top_per_fbin.tsv", sep="\t", index=False, float_format="%.4g")
sel = pd.concat([e[(e.fbin == b) & (e.acc != "NO_PFAM") & (e.obs >= 30) & (e.q < 0.01)].nlargest(6, "log2_obs_exp") for b in (0, 2, 4, 6, 8, 10)]).acc.unique()
H = e[e.acc.isin(sel)].pivot(index="acc", columns="fbin", values="log2_obs_exp").loc[:, range(11)]
H = H.loc[H.apply(lambda r: np.argmax(r.values) + r.values.argmax() * 0, axis=1).sort_values(kind="stable").index]
names = e.drop_duplicates("acc").set_index("acc").pname
fig, ax = plt.subplots(figsize=(7.5, 0.2 * len(H) + 1.5)); im = ax.imshow(H.values, cmap="BrBG_r", vmin=-3, vmax=3, aspect="auto")
ax.set_yticks(range(len(H))); ax.set_yticklabels([f"{a} {names[a]}" for a in H.index], fontsize=6); ax.set_xticks(range(11)); ax.set_xticklabels(FB, rotation=40, ha="right", fontsize=7)
ax.set_xlabel("protein IDR fraction bin"); fig.colorbar(im, label="log2(observed / expected given length)", shrink=.6)
fig.tight_layout(); fig.savefig(O / "D1_pfam_by_fraction_bin.png", dpi=200); plt.close(fig)
np_ = e[e.acc == "NO_PFAM"].set_index("fbin"); fig, ax = plt.subplots(figsize=(6, 3.6))
ax.bar(range(11), np_.obs / (pf.groupby("fbin").n.sum().reindex(range(11)) if False else tot.groupby("fbin").n.sum().reindex(range(11))) * 100, color=BLUE)
ax.set_xticks(range(11)); ax.set_xticklabels(FB, rotation=40, ha="right", fontsize=7); ax.set_ylabel("% of proteins with no Pfam domain"); ax.set_xlabel("protein IDR fraction bin")
fig.tight_layout(); fig.savefig(O / "D2_no_pfam_by_fraction_bin.png", dpi=200); plt.close(fig)
# number of domain families per bin and domains per protein would need protein-level data; not computed here.

# ---------- domain context
dc = pd.read_parquet(D / "domain_context.parquet"); dc = dc[dc.n >= 500].copy()
dc.to_csv(O / "domain_context_ranked.tsv", sep="\t", index=False, float_format="%.4f")
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
axes[0].scatter(dc.idr_upstream * 100, dc.idr_downstream * 100, s=5, alpha=.35, color=BLUE, linewidths=0)
for _, r in pd.concat([dc.nlargest(6, "idr_upstream"), dc.nlargest(6, "idr_downstream")]).iterrows(): axes[0].annotate(r.pname, (r.idr_upstream * 100, r.idr_downstream * 100), fontsize=6)
axes[0].set_xlabel("% of domains with an IDR ending within 30 aa upstream"); axes[0].set_ylabel("% with an IDR starting within 30 aa downstream")
axes[1].scatter(dc.rel_pos, dc.overlaps_idr * 100, s=5, alpha=.35, color=ORANGE, linewidths=0)
axes[1].set_xlabel("mean relative position of the domain (0 = N terminus)"); axes[1].set_ylabel("% of domains overlapping an IDR segment")
for a in axes: a.grid(color=GRID)
fig.tight_layout(); fig.savefig(O / "D3_domain_context.png", dpi=200); plt.close(fig)

# ---------- composition
cf = D / "aa_composition.parquet"
if cf.exists():
    ac = pd.read_parquet(cf).merge(reps, on="species_prefix"); AA = list("ACDEFGHIKLMNPQRSTVWY")
    def fr(df): s = df[AA].sum(); return s / s.sum()
    allr = np.log2(fr(ac[ac.cls == "idr"]) / fr(ac[ac.cls == "ordered_protein"]))
    byp = pd.DataFrame({p: np.log2(fr(ac[(ac.cls == "idr") & (ac.PHYLUM == p)]) / fr(ac[(ac.cls == "ordered_protein") & (ac.PHYLUM == p)])) for p in ph})
    byp["all"] = allr; byp.to_csv(O / "composition_log2_idr_vs_ordered_by_phylum.tsv", sep="\t", float_format="%.4f")
    order = allr.sort_values().index.tolist()
    fig, ax = plt.subplots(figsize=(8, 4.8)); im = ax.imshow(byp.loc[order].values, cmap="BrBG_r", vmin=-1.2, vmax=1.2, aspect="auto")
    ax.set_yticks(range(20)); ax.set_yticklabels(order); ax.set_xticks(range(len(byp.columns))); ax.set_xticklabels(byp.columns, rotation=40, ha="right", fontsize=7)
    fig.colorbar(im, label="log2(IDR residues / residues of proteins with no IDR)", shrink=.7); fig.tight_layout(); fig.savefig(O / "C1_composition_by_phylum.png", dpi=200); plt.close(fig)
    # per-genome composition vs GC
    g1 = ac[ac.cls == "idr"].set_index("species_prefix")[AA]; g1 = g1.div(g1.sum(1), axis=0).join(gi.set_index("species_prefix")[["gc_pct"]]).dropna()
    rho = {a: g1[a].corr(g1.gc_pct, method="spearman") for a in AA}
    fig, ax = plt.subplots(figsize=(6, 3.4)); s = pd.Series(rho).sort_values(); ax.bar(s.index, s.values, color=[ORANGE if v > 0 else PURPLE for v in s.values])
    ax.set_ylabel("Spearman rho (IDR amino-acid share, genome GC)"); ax.grid(axis="y", color=GRID); fig.tight_layout(); fig.savefig(O / "C2_idr_composition_vs_gc.png", dpi=200); plt.close(fig)
    pd.Series(rho).to_csv(O / "composition_idr_vs_gc_spearman.tsv", sep="\t", header=["spearman_rho"], float_format="%.4f")
print("done")
