#!/usr/bin/env python3
"""Phylogenetic independent contrasts (Felsenstein 1985) for intron traits on the CANDIDATE genus tree (v1_candidate; not a CURRENT reference tree).
Run with /usr/bin/python3.12 from the repo root.
FIXED BEFORE RESULTS (2026-12-11):
  * Tree: bfd_tree_odb12.support.rooted_outgroup.nwk. Drop the 5 outgroups and tips flagged low_occupancy (tip_map). Tips = one genome per genus.
  * Traits come from trends/genome_table.tsv.gz for the tip's genome (n_introns >= 1000 only); tips without data are pruned.
  * Branch lengths below 1e-6 are set to 1e-6. Polytomies are resolved by sequential pairing with zero-length internal branches.
  * Statistic: Pearson r of standardised contrasts through the origin (contrast signs set so x > 0), 95% bootstrap interval over contrasts (1,000).
    Notable = |r| >= 0.30 and the interval excludes 0 (the same rule as the non-phylogenetic table).
  * Exploratory: the tree is a candidate, built by FastTree on 80 markers. The reference-tree choice is the owner's."""
import sys, numpy as np, pandas as pd
from Bio import Phylo
sys.setrecursionlimit(20000)
B = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/resources/bfd_tree/v1_candidate"
tm = pd.read_csv(f"{B}/tip_map.tsv", sep="\t"); gt = pd.read_csv("docs/intron_survey/2026-12-11/trends/genome_table.tsv.gz", sep="\t").drop(columns=["LOCUSTAG"])
keep = tm[(tm.outgroup == 0) & (tm.low_occupancy == 0)].merge(gt, left_on="LOCUSTAG", right_on="genome", how="inner")
tree = Phylo.read(f"{B}/bfd_tree_odb12.support.rooted_outgroup.nwk", "newick")
tipset = set(keep.LOCUSTAG); T = keep.set_index("LOCUSTAG")
tree.prune  # noqa
for t in [t for t in tree.get_terminals() if t.name not in tipset]: tree.prune(t)
print("tips with data:", len(tree.get_terminals()), flush=True)
TR = ["log2_len", "log10_genome", "genome_gc", "gc_mean", "introns_per_tx", "frac_3n"]
def pic(node, vals, out):
    """returns (state vector, extra branch length) for node; appends contrasts to out."""
    if node.is_terminal(): return vals[node.name].copy(), max(node.branch_length or 0, 1e-6)
    items = [pic(c, vals, out) for c in node.clades]
    s, v = items[0]
    for s2, v2 in items[1:]:
        out.append(((s - s2) / np.sqrt(v + v2)))
        s = (s * v2 + s2 * v) / (v + v2); v = v * v2 / (v + v2) if (v + v2) > 0 else 0
        v = v  # the node's own branch is added below
    return s, v + max(node.branch_length or 0, 1e-6)
vals = {n: T.loc[n, TR].astype(float).values for n in T.index if n in tipset}
vals = {k: v for k, v in vals.items() if not np.isnan(v).any()}
for t in [t for t in tree.get_terminals() if t.name not in vals]: tree.prune(t)
out = []; pic(tree.root, vals, out); C = np.array(out); print("contrasts", C.shape, flush=True)
rng = np.random.default_rng(1); rows = []
for x, y in [("log2_len", "log10_genome"), ("log2_len", "genome_gc"), ("log2_len", "gc_mean"), ("log2_len", "introns_per_tx"), ("introns_per_tx", "log10_genome"), ("gc_mean", "genome_gc"), ("frac_3n", "log2_len")]:
    i, j = TR.index(x), TR.index(y); cx, cy = C[:, i], C[:, j]; sg = np.where(cx < 0, -1, 1); cx, cy = cx * sg, cy * sg
    r = lambda a, b: float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))
    r0 = r(cx, cy); bs = [r(cx[k], cy[k]) for k in (rng.integers(0, len(cx), len(cx)) for _ in range(1000))]
    lo, hi = np.percentile(bs, [2.5, 97.5]); rows.append(dict(x=x, y=y, contrasts=len(cx), r=r0, lo=lo, hi=hi, notable=bool(abs(r0) >= 0.3 and (lo > 0 or hi < 0))))
R = pd.DataFrame(rows); R.round(3).to_csv("docs/intron_survey/2026-12-11/trends/pic_correlations.tsv", sep="\t", index=False); print(R.round(3).to_string())
