#!/usr/bin/env python3
"""Check C (CHECKS_DESIGN.md): paralog divergence of IDR content against dS. Usage: 11_paralogs.py DATADIR OUTDIR."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import rankdata
D, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
gi = pd.read_parquet(D / "genome_idr.parquet", columns=["species_prefix", "PHYLUM", "CLASS"])
pf = pd.read_parquet(D / "prot_flags.parquet", columns=["species_prefix", "protein_id", "length", "f", "model"])
pf = pf[pf.model == "complete"].set_index(["species_prefix", "protein_id"])
pr = pd.read_parquet(D / "paralog_pairs.parquet")
print("pairs", len(pr), "genomes", pr.species_prefix.nunique(), flush=True)
a = pr.merge(pf.reset_index().rename(columns={"protein_id": "protein1", "length": "l1", "f": "f1"})[["species_prefix", "protein1", "l1", "f1"]], on=["species_prefix", "protein1"])
a = a.merge(pf.reset_index().rename(columns={"protein_id": "protein2", "length": "l2", "f": "f2"})[["species_prefix", "protein2", "l2", "f2"]], on=["species_prefix", "protein2"])
a["d_idr"] = (a.f1 - a.f2).abs(); a["d_len"] = np.abs(np.log2(a.l1 / a.l2))
print("pairs with both complete models", len(a), flush=True)
rng = np.random.default_rng(7)
def partial_rho(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    def res(u): b = np.polyfit(rz, u, 1); return u - np.polyval(b, rz)
    ex, ey = res(rx), res(ry); return float(np.corrcoef(ex, ey)[0, 1])
rows = []
for sp, d in a.groupby("species_prefix"):
    if len(d) < 50: continue
    allp = pf.loc[sp]; L = allp.length.values; F = allp.f.values; n = len(d)
    # control pairs: random non-paralog pairs, matched to each real pair on d_len (bins of 0.1)
    i = rng.integers(0, len(L), size=(n * 30, 2)); i = i[i[:, 0] != i[:, 1]]
    cl = np.abs(np.log2(L[i[:, 0]] / L[i[:, 1]])); cd = np.abs(F[i[:, 0]] - F[i[:, 1]]); cb = np.floor(cl / 0.1).astype(int)
    pool = pd.DataFrame({"b": cb, "d": cd}).groupby("b").d.apply(np.array).to_dict()
    ctrl = [rng.choice(pool[b]) for b in np.floor(d.d_len.values / 0.1).astype(int) if b in pool]
    rho = partial_rho(d.d_idr.values, d.dS.values, d.d_len.values)
    bins = pd.cut(d.dS, [0.01, 0.1, 0.5, 1.5]); m = d.groupby(bins, observed=False).d_idr.mean()
    rows.append(dict(species_prefix=sp, n_pairs=n, partial_rho=rho, d_idr_dS_0p01_0p1=m.iloc[0], d_idr_dS_0p1_0p5=m.iloc[1], d_idr_dS_0p5_1p5=m.iloc[2],
                     mean_d_idr_pairs=d.d_idr.mean(), mean_d_idr_control=float(np.mean(ctrl)) if ctrl else np.nan, n_control=len(ctrl)))
G = pd.DataFrame(rows).merge(gi, on="species_prefix"); G.to_csv(O / "paralog_genome.tsv.gz", sep="\t", index=False, float_format="%.5f")
cl = gi.CLASS.value_counts(); cl = cl[cl >= 8].index
S = []
for k, g in G.groupby("CLASS"):
    if k not in cl or len(g) < 5: continue
    S.append(dict(CLASS=k, n_genomes=len(g), median_partial_rho=g.partial_rho.median(), share_positive=(g.partial_rho > 0).mean(), median_pairs=g.n_pairs.median(),
                  median_d_idr_pairs=g.mean_d_idr_pairs.median(), median_d_idr_control=g.mean_d_idr_control.median()))
S = pd.DataFrame(S).sort_values("median_partial_rho"); S.to_csv(O / "paralog_class_summary.tsv", sep="\t", index=False, float_format="%.4f")
pos = (S.share_positive > 0.5).mean()
print(S.round(3).to_string())
print("genomes", len(G), "pooled median partial rho", round(G.partial_rho.median(), 4), "classes with median rho > 0:", int((S.median_partial_rho > 0).sum()), "of", len(S))
