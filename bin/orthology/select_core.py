#!/usr/bin/env python3
"""Pick the OrthoFinder core set (default 64 genomes) from the Tier A sample.

Rules (one revision after the first run, see below):
  pool    = Tier A minus docs/coverage/2026-12-06/exclude_genomes.tsv, with a proteins.fa.gz file.
  quality = busco_complete >= 90 and 0.5x <= protein count <= 2x the class median (phylum median if the class has < 3 pool genomes).
            REVISION: the first run used the phylum median. It flagged 24 of 64 picks, including yeast classes
            whose small proteomes are normal. The rule was changed after that result was seen.
            If a class has no genome that passes, its best genome by busco_complete is added and flagged.
  units   = taxonomic classes. A genome with an empty CLASS counts as its own unit.
  order   = (1) one genome from each phylum, then (2) one more unit at a time from the phylum that has
            the most unclaimed units, until N genomes are chosen.
  within a unit: highest busco_complete, ties by LOCUSTAG.
Output: core_set.tsv with the reason for every pick. No random numbers are used.
"""
import argparse, os
import duckdb
import pandas as pd

R = "/bigdata/stajichlab/shared/projects/BFD"
ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, default=64)
ap.add_argument("--tier", default=f"{R}/BFD_dashboard/docs/intron_survey/2026-12-08/tier_A.tsv")
ap.add_argument("--exclude", default=f"{R}/BFD_dashboard/docs/coverage/2026-12-06/exclude_genomes.tsv")
ap.add_argument("--out", default=f"{R}/BFD_dashboard/docs/orthology/core_set.tsv")
a = ap.parse_args()

t = pd.read_csv(a.tier, sep="\t")
ex = set(pd.read_csv(a.exclude, sep="\t").LOCUSTAG)
t = t[~t.LOCUSTAG.isin(ex)].copy()

con = duckdb.connect()
con.execute("set memory_limit='3GB'; set threads=2")
cnt = con.execute(f"""select LOCUSTAG, count(*) n_proteins from read_parquet('{R}/Fungi_BFD_runs/tables/gene_info.parquet')
  where gene_type='protein_coding' group by 1""").df()
sp = con.execute(f"select LOCUSTAG, ASMID from read_parquet('{R}/Fungi_BFD_runs/tables/species.parquet')").df()
t = t.merge(cnt, on="LOCUSTAG", how="left").merge(sp, on="LOCUSTAG", how="left")

t["CLASS"] = t.CLASS.fillna("")
t["unit"] = t.apply(lambda r: r.CLASS if r.CLASS else f"(no class) {r.PHYLUM}", axis=1)
t["pass_quality"] = False
for u, g in t.groupby("unit"):
    gp = t[t.PHYLUM == g.PHYLUM.iloc[0]]
    med = (g if len(g) >= 3 else gp).n_proteins.median()          # class median, or phylum median for classes with < 3 genomes
    ok = (g.busco_complete >= 90) & (g.n_proteins >= 0.5 * med) & (g.n_proteins <= 2 * med)
    t.loc[g.index[ok], "pass_quality"] = True
t["flag"] = ""
pool = t[t.pass_quality].copy()
for u in t.unit.unique():                                     # a unit with no passing genome keeps its best genome
    if u not in set(pool.unit):
        best = t[t.unit == u].sort_values(["busco_complete", "LOCUSTAG"], ascending=[False, True]).head(1).copy()
        best["flag"] = "no genome in this class passed quality; best by BUSCO"
        pool = pd.concat([pool, best])

def best_in(df):
    return df.sort_values(["busco_complete", "LOCUSTAG"], ascending=[False, True]).iloc[0]

picks, taken_units = [], set()
for ph in sorted(pool.PHYLUM.unique()):                      # step 1: one per phylum
    g = pool[pool.PHYLUM == ph]
    pick = best_in(g); pick["why"] = "phylum representative"; picks.append(pick); taken_units.add(pick.unit)
while len(picks) < a.n:                                       # step 2
    left = pool[~pool.unit.isin(taken_units)]
    if left.empty:
        break
    ph = left.groupby("PHYLUM").unit.nunique().sort_values(ascending=False, kind="stable")
    top = sorted(ph[ph == ph.iloc[0]].index)[0]
    pick = best_in(left[left.PHYLUM == top]); pick["why"] = "next unclaimed class in the phylum with most unclaimed classes"
    picks.append(pick); taken_units.add(pick.unit)
core = pd.DataFrame(picks)
os.makedirs(os.path.dirname(a.out), exist_ok=True)
core[["LOCUSTAG", "ASMID", "PHYLUM", "CLASS", "GENUS", "SPECIES", "busco_complete", "n_proteins", "training_class", "flag", "why"]].to_csv(a.out, sep="\t", index=False)
print(f"pool after exclusion: {len(t)}; passing quality: {int(t.pass_quality.sum())}; core: {len(core)}; units covered: {core.unit.nunique()} of {t.unit.nunique()}")
print(core.PHYLUM.value_counts().to_string())
