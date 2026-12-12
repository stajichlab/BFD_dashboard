#!/usr/bin/env python3
"""Summarise intronfate results for the core-64 ortholog families (tiers B and C).
Rules are in docs/orthology/intronfate_plan.md (written before the results were viewed).
Per tier: positions, singleton share, per-tip retention of shared positions, terminal-branch Dollo counts.
Across tiers: Spearman rho of per-branch losses (rule: consistent when rho >= 0.8).
Per tip: retention against annotation training class and phylum.
Usage: intronfate_summary.py --run <core64 dir> --core docs/orthology/core_set.tsv --out docs/orthology/intronfate_core64
"""
import argparse, csv, os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, kruskal

ap = argparse.ArgumentParser()
ap.add_argument("--run", required=True); ap.add_argument("--core", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
core = pd.read_csv(a.core, sep="\t").set_index("LOCUSTAG")
if "training_class" not in core.columns:      # the 98-genome table has none: take it from the first 64, mark the rest unknown
    c64 = pd.read_csv(os.path.join(os.path.dirname(a.core), "core_set.tsv"), sep="\t").set_index("LOCUSTAG")
    core["training_class"] = c64.training_class.reindex(core.index).fillna("not_assigned")
if "SUBPHYLUM" not in core.columns:
    core["SUBPHYLUM"] = ""
tiers = ["B_partial", "C_hog"]
res, tipt, br = {}, {}, {}
for T in tiers:
    d = f"{a.run}/results_intronfate/{T}/combined"
    m = pd.read_csv(f"{d}/matrix.tsv", sep="\t", comment="#", dtype=str)
    taxa = [c for c in m.columns if c in core.index]
    x = m[taxa].replace({"1": 1, "0": 0, "?": np.nan}).astype(float)
    n_pres = x.sum(axis=1)                                   # taxa carrying each position
    shared = n_pres >= 2
    obs = x.notna()
    t = pd.DataFrame({
        "present_all": x.sum(axis=0), "observable_all": obs.sum(axis=0),
        "present_shared": x[shared].sum(axis=0), "observable_shared": obs[shared].sum(axis=0)})
    t["retention_shared"] = t.present_shared / t.observable_shared
    t["frac_present_all"] = t.present_all / t.observable_all
    b = pd.read_csv(f"{d}/dollo_branches.tsv", sep="\t")
    term = b[b.n_tips == 1].set_index("branch")[["gains", "losses"]]
    t = t.join(term.rename(columns={"gains": "term_gains", "losses": "term_losses"}))
    tipt[T] = t
    br[T] = b.set_index("node")
    diag = pd.read_csv(f"{a.run}/results_intronfate/{T}/diagnostics.tsv", sep="\t")
    res[T] = dict(positions=len(m), taxa=len(taxa), shared_positions=int(shared.sum()),
                  singleton_share=float((n_pres == 1).mean()), dollo_gains=int(b.gains.sum()), dollo_losses=int(b.losses.sum()),
                  families=int(m.family.nunique()), diag=dict(zip(diag.iloc[:, 0], diag.iloc[:, 1])))

out = []
w = out.append
NG = len(core)
w(f"# intronfate on the core {NG} genomes: ortholog families, tiers B and C\n")
w(f"Script `bin/orthology/intronfate_summary.py`. Plan and rules: `docs/orthology/intronfate_plan.md`. "
  f"Tree: candidate tree pruned to the {NG} genomes (not a reference tree). Dollo counts depend on the root.\n")
w("## Tier totals\n")
w("| tier | families | positions | shared by >= 2 taxa | singleton share | Dollo gains | Dollo losses |\n|---|---|---|---|---|---|---|")
for T in tiers:
    r = res[T]
    w(f"| {T} | {r['families']:,} | {r['positions']:,} | {r['shared_positions']:,} | {r['singleton_share']:.3f} | {r['dollo_gains']:,} | {r['dollo_losses']:,} |")
w("\nDollo gives one gain per position by construction, so total gains equal positions. Singleton positions (one taxon) cannot be told apart from annotation errors or lineage-specific gains.\n")
w("Diagnostics (counts):\n")
for T in tiers:
    w(f"- {T}: " + ", ".join(f"{k} {v}" for k, v in res[T]["diag"].items()))
w("\n`no_cds` records are tRNA and similar genes (checked on one genome). Other diagnostics are described in the intronfate docs.\n")

# tier consistency on per-branch losses
j = br["B_partial"][["losses", "n_tips"]].join(br["C_hog"][["losses"]], lsuffix="_B", rsuffix="_C", how="inner")  # branches present in both tiers (tips with no data drop out of a tier)
rho = spearmanr(j.losses_B, j.losses_C)
w("## Tier consistency\n")
w(f"Per-branch Dollo losses, tier B against tier C, {len(j)} branches: Spearman rho {rho.statistic:.3f} (rule: consistent when rho >= 0.8).")
jt = j[j.n_tips == 1]
rt = spearmanr(jt.losses_B, jt.losses_C)
w(f"Terminal branches only ({len(jt)}): rho {rt.statistic:.3f}.")
tj = pd.concat([tipt["B_partial"].retention_shared, tipt["C_hog"].retention_shared], axis=1, join="inner").dropna()
rr = spearmanr(tj.iloc[:, 0], tj.iloc[:, 1])
w(f"Per-tip retention of shared positions, tier B against tier C ({len(tj)} tips with data in both): rho {rr.statistic:.3f}.\n")

# tip table
tt = core[["PHYLUM", "SUBPHYLUM", "CLASS", "SPECIES", "training_class", "busco_complete", "n_proteins"]].copy()
for T in tiers:
    s = tipt[T][["observable_shared", "retention_shared", "frac_present_all", "term_losses"]]
    tt = tt.join(s.add_suffix("_" + T[0]))
tt.to_csv(a.out + "_per_tip.tsv", sep="\t")
w("## Per-tip retention of shared positions\n")
w("Retention = positions present / positions observable, among positions present in at least two taxa. "
  "It is high where the genome keeps many ancestral introns. It is also lowered by missed introns in the annotation.\n")
for T in tiers:
    c = T[0]
    d0 = tt.dropna(subset=[f"retention_shared_{c}"])
    d = d0[d0[f"observable_shared_{c}"] >= 200]        # plan rule: fewer than 200 informative sites is not interpreted
    w(f"### Tier {T}\n")
    w(f"Tips with any data: {len(d0)}. Tips with >= 200 observable shared positions (interpreted): {len(d)}. "
      f"Not interpreted: " + ", ".join(f"{r.SPECIES} ({r.PHYLUM}, {int(r[f'observable_shared_{c}'])})" for _, r in d0[d0[f'observable_shared_{c}'] < 200].iterrows()) + ".\n")
    w(f"Of the interpreted tips:  Median retention {d[f'retention_shared_{c}'].median():.3f} "
      f"(min {d[f'retention_shared_{c}'].min():.3f}, max {d[f'retention_shared_{c}'].max():.3f}).\n")
    by = d.groupby("PHYLUM")[f"retention_shared_{c}"].agg(["count", "median"]).sort_values("median", ascending=False)
    w("| phylum | tips | median retention |\n|---|---|---|")
    for p, r in by.iterrows():
        w(f"| {p} | {int(r['count'])} | {r['median']:.3f} |")
    if (d.SUBPHYLUM != "").any():
        bs = d.groupby(["PHYLUM", "SUBPHYLUM"])[f"retention_shared_{c}"].agg(["count", "median"])
        w("\n| phylum | subphylum | interpreted tips | median retention |\n|---|---|---|---|")
        for (p_, sp_), r in bs.iterrows():
            w(f"| {p_} | {sp_} | {int(r['count'])} | {r['median']:.3f} |")
    g = [v[f"retention_shared_{c}"].values for _, v in d.groupby("training_class") if len(v) >= 3]
    names = [k for k, v in d.groupby("training_class") if len(v) >= 3]
    g = [x for x, n in zip(g, names) if n != "not_assigned"]; names = [n for n in names if n != "not_assigned"]
    if len(g) >= 2:
        k = kruskal(*g)
        w(f"\nBy training class ({', '.join(f'{n} n={len(x)}' for n, x in zip(names, g))}): Kruskal-Wallis p = {k.pvalue:.3g}. "
          "Training class and lineage are confounded, so this does not separate them.\n")
    else:
        w("\nToo few tips per training class for a test.\n")
import glob, re
share = {}
for T in tiers:
    tm = pd.read_csv(f"{a.run}/families/{T}/taxon_map.tsv", sep="\t", header=None, names=["prot", "tag"])
    ph = tm.tag.map(core.PHYLUM)
    share[T] = (ph == "Ascomycota").mean(), len(tm)
asc = int((core.PHYLUM == "Ascomycota").sum())
w("## Reading limits\n")
w("- A missed intron looks like a loss. A false intron looks like a gain. No per-intron junction support exists yet.")
w(f"- Ascomycota share of family sequences: tier B {share['B_partial'][0]*100:.1f}% of {share['B_partial'][1]:,}, tier C {share['C_hog'][0]*100:.1f}% of {share['C_hog'][1]:,} ({asc} of {NG} genomes are Ascomycota).")
w(f"- Rates are per branch of this {NG}-tip tree and are not lineage rates in BFD.")
open(a.out + "_report.md", "w").write("\n".join(out) + "\n")
print("\n".join(out))
