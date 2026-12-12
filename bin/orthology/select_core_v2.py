#!/usr/bin/env python3
"""Extend the OrthoFinder core set so that every non-Ascomycota subphylum has at least 4 genomes (or all its tips if fewer).

Written 2026-12-12 at the owner's request, before the extended set was viewed.
Rules:
  keep    = all genomes of the first core set (core_set.tsv).
  pool    = tips of the candidate tree (tip_map.tsv) minus docs/coverage/2026-12-06/exclude_genomes.tsv.
  target  = for each subphylum outside Ascomycota: min(4, tips in the pool). Ascomycota is unchanged.
  add     = one genome at a time, farthest-point on patristic distance (candidate tree) from the genomes already chosen
            in the same subphylum. Candidates that pass quality (busco_complete >= 90 and 0.5x-2x the subphylum median
            protein count) come first. If none passes, the best busco_complete is used and flagged.
  also    = Antarctomyces pellizariae (F4ABCCAB) and the best-BUSCO tip of Antarctolithicomycotina, added by request.
            The request said 'Antarcticomyces'. Both near matches are added.
Order within a tie: higher busco_complete, then LOCUSTAG. No random numbers are used.
Usage: select_core_v2.py [--out docs/orthology/core_set_v2.tsv]
"""
import argparse, os
import duckdb
import pandas as pd
from Bio import Phylo

R = "/bigdata/stajichlab/shared/projects/BFD"
ap = argparse.ArgumentParser()
ap.add_argument("--core1", default=f"{R}/BFD_dashboard/docs/orthology/core_set.tsv")
ap.add_argument("--exclude", default=f"{R}/BFD_dashboard/docs/coverage/2026-12-06/exclude_genomes.tsv")
ap.add_argument("--out", default=f"{R}/BFD_dashboard/docs/orthology/core_set_v2.tsv")
ap.add_argument("--min-per-subphylum", type=int, default=4)
a = ap.parse_args()
V = f"{R}/Fungi_BFD_runs/resources/bfd_tree/v1_candidate/"
tm = pd.read_csv(V + "tip_map.tsv", sep="\t")
tm = tm[tm.PHYLUM.notna() & (tm.outgroup == 0)].copy()
ex = set(pd.read_csv(a.exclude, sep="\t").LOCUSTAG)
tm = tm[~tm.LOCUSTAG.isin(ex)]
con = duckdb.connect(); con.execute("set memory_limit='3GB'; set threads=2")
sp = con.execute(f"select LOCUSTAG, SUBPHYLUM from read_parquet('{R}/Fungi_BFD_runs/tables/species.parquet')").df()
cnt = con.execute(f"""select LOCUSTAG, count(*) n_proteins from read_parquet('{R}/Fungi_BFD_runs/tables/gene_info.parquet')
  where gene_type='protein_coding' group by 1""").df()
tm = tm.merge(sp, on="LOCUSTAG", how="left").merge(cnt, on="LOCUSTAG", how="left")
tm["SUBPHYLUM"] = tm.SUBPHYLUM.fillna("(none) " + tm.PHYLUM)
core1 = pd.read_csv(a.core1, sep="\t")
tree = Phylo.read(V + "bfd_tree_odb12.support.rooted_outgroup.nwk", "newick")
tip = {t.name: t for t in tree.get_terminals()}

def dist(x, y):
    return tree.distance(tip[x], tip[y])

chosen = {}                         # LOCUSTAG -> (why, flag)
for L in core1.LOCUSTAG:
    chosen[L] = ("first core set", "")
for sub, g in tm[tm.PHYLUM != "Ascomycota"].groupby("SUBPHYLUM"):
    target = min(a.min_per_subphylum, len(g))
    med = g.n_proteins.median()
    g = g.assign(ok=(g.busco_complete >= 90) & (g.n_proteins >= 0.5 * med) & (g.n_proteins <= 2 * med))
    while sum(1 for L in g.LOCUSTAG if L in chosen) < target:
        have = [L for L in g.LOCUSTAG if L in chosen]
        cand = g[~g.LOCUSTAG.isin(chosen)]
        pool = cand[cand.ok] if cand.ok.any() else cand
        flag = "" if cand.ok.any() else "no candidate passed quality; best by BUSCO"
        if have:
            pool = pool.assign(d=[min(dist(L, h) for h in have) for L in pool.LOCUSTAG])
            pick = pool.sort_values(["d", "busco_complete", "LOCUSTAG"], ascending=[False, False, True]).iloc[0]
        else:
            pick = pool.sort_values(["busco_complete", "LOCUSTAG"], ascending=[False, True]).iloc[0]
        chosen[pick.LOCUSTAG] = (f"subphylum minimum ({sub})", flag)
# requested additions
chosen.setdefault("F4ABCCAB", ("requested: Antarctomyces pellizariae", ""))
ac = tm[tm.SUBPHYLUM == "Antarctolithicomycotina"].sort_values(["busco_complete", "LOCUSTAG"], ascending=[False, True])
if len(ac):
    chosen.setdefault(ac.iloc[0].LOCUSTAG, ("requested: Antarctolithica (Antarctolithicomycotina)", ""))
else:
    print("no Antarctolithicomycotina tip in the pool")

meta = pd.read_csv(f"{R}/BFD_dashboard/docs/intron_survey/2026-12-08/tier_A.tsv", sep="\t").set_index("LOCUSTAG")
out = tm[tm.LOCUSTAG.isin(chosen)].copy()
out["why"] = out.LOCUSTAG.map(lambda L: chosen[L][0]); out["flag"] = out.LOCUSTAG.map(lambda L: chosen[L][1])
out["in_first_core"] = out.LOCUSTAG.isin(core1.LOCUSTAG)
missing = set(chosen) - set(out.LOCUSTAG)
if missing:
    print("chosen but not in the tip pool:", sorted(missing))
out = out[["LOCUSTAG", "ASMID", "PHYLUM", "SUBPHYLUM", "CLASS", "GENUS", "SPECIES", "busco_complete", "n_proteins", "in_first_core", "why", "flag"]]
out.sort_values(["PHYLUM", "SUBPHYLUM", "CLASS", "LOCUSTAG"]).to_csv(a.out, sep="\t", index=False)
print(f"genomes: {len(out)} (first core {len(core1)}, added {len(out) - len(core1)})")
print(out.groupby(["PHYLUM", "SUBPHYLUM"]).size().to_string())
print("flagged:", int((out.flag != '').sum()))
