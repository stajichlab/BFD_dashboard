#!/usr/bin/env python3
"""Check E (CHECKS_DESIGN.md): IDR excess in TF families against family size, phylogenetic independent contrasts.
Usage: 12_tf_pic.py DATADIR TREEDIR OUTDIR."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from Bio import Phylo
from scipy import stats
sys.setrecursionlimit(100000)
D, TD, O = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]); O.mkdir(parents=True, exist_ok=True)
pf = pd.read_parquet(D / "prot_flags.parquet", columns=["species_prefix", "protein_id", "lbin", "f"])
base = pf.groupby("lbin").f.mean(); pf["exc"] = pf.f - pf.lbin.map(base)
tf = pd.read_parquet(D / "tf_proteins.parquet").merge(pf[["species_prefix", "protein_id", "exc"]], on=["species_prefix", "protein_id"])
tm = pd.read_csv(TD / "tip_map.tsv", sep="\t"); keep = set(tm[(tm.low_occupancy == 0) & (tm.outgroup == 0)].LOCUSTAG)
tree = Phylo.read(TD / "bfd_tree_odb12.support.rooted_outgroup.nwk", "newick")
tips = {c.name for c in tree.get_terminals()} & keep & set(tf.species_prefix)
print("tips", len(tips), "families", tf.tf_family.nunique(), flush=True)
agg = tf[tf.species_prefix.isin(tips)].groupby(["tf_family", "species_prefix"]).agg(n=("exc", "size"), x=("exc", "mean")).reset_index()
def pic(x, y):
    xs, ys = [], []
    def rec(c):
        if c.is_terminal():
            return (x[c.name], y[c.name], max(c.branch_length or 0, 1e-6)) if c.name in x else None
        kids = [k for k in (rec(ch) for ch in c.clades) if k is not None]
        bl = max(c.branch_length or 0, 1e-6) if c is not tree.root else 0
        if not kids: return None
        if len(kids) == 1: a, b, l = kids[0]; return a, b, l + bl
        a, b, l = kids[0]
        for a2, b2, l2 in kids[1:]:
            v = l + l2; xs.append((a - a2) / np.sqrt(v)); ys.append((b - b2) / np.sqrt(v))
            a, b = (a * l2 + a2 * l) / v, (b * l2 + b2 * l) / v; l = l * l2 / v
        return a, b, l + bl
    rec(tree.root)
    xs, ys = np.array(xs), np.array(ys); s = np.sign(xs); s[s == 0] = 1; xs, ys = xs * s, ys * s
    r = float((xs * ys).sum() / np.sqrt((xs ** 2).sum() * (ys ** 2).sum())); k = len(xs)
    t = r * np.sqrt((k - 1) / max(1e-12, 1 - r * r)); p = 2 * stats.t.sf(abs(t), k - 1)
    return r, k, p
rows = []
for fam, d in agg.groupby("tf_family"):
    d = d[d.n >= 3]
    if len(d) < 400: continue
    x = dict(zip(d.species_prefix, d.x)); y = dict(zip(d.species_prefix, np.log10(d.n)))
    r, k, p = pic(x, y); rho = stats.spearmanr(d.x, np.log10(d.n))
    rows.append(dict(tf_family=fam, n_tips=len(d), median_family_size=d.n.median(), mean_idr_excess=d.x.mean(), tip_spearman=rho.statistic, pic_r=r, n_contrasts=k, p=p))
E = pd.DataFrame(rows)
order = E.p.rank(); E["q"] = np.minimum(1, E.p * len(E) / order); E = E.sort_values("p")
E["link"] = (E.q < 0.05) & (E.pic_r.abs() >= 0.15)
E.to_csv(O / "tf_family_size_pic.tsv", sep="\t", index=False, float_format="%.5g")
print(E.round(4).to_string()); print("families tested", len(E), "with link", int(E.link.sum()))
