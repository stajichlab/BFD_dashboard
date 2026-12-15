#!/usr/bin/env python3
"""Phase 1 selection screen, step 1: choose the taxa.  Deterministic, no random numbers.

Pool    = genomes with busco_genome.complete_pct >= 90, a proteins file and a CDS file, not in
          docs/coverage/*/exclude_genomes.tsv, and not FC3CA7AA (taxonomy pending, kept out of the HHK work).
Onygenales: one genome per genus (genus must be known).  A second genome from a different SPECIES is added
          for genera with >= 5 pool genomes.  Within a unit: highest complete_pct, then fewest contigs, then LOCUSTAG.
Outgroups: Eurotiales, one genome per genus, families taken in turn (round robin, largest family first)
          until N_EURO genera; Chaetothyriales, one genome per genus from distinct families, up to N_CHAETO.
Output: docs/analyses/onygenales_selection/data/taxa.tsv (with reason for each pick), taxa_skipped.tsv.
"""
import glob, os, re, sys
import duckdb, pandas as pd

R = "/bigdata/stajichlab/shared/projects/BFD"
ROOT = f"{R}/BFD_dashboard"
OUT = f"{ROOT}/docs/analyses/onygenales_selection/data"
N_EURO, N_CHAETO = 10, 3
EXTRA_MIN = 5
EXCL_LOCUS = {"FC3CA7AA"}


def sample_tag(species, strain):
    st = (strain if isinstance(strain, str) else "").split(";")[0].replace(":", " ").strip().strip("*").replace("*", "-")
    s = (str(species) + " " + st).replace('"', "").replace("'", "")
    return re.sub(r"[\s/#\[\]\?\{\}]+", "_", s).strip("_")


con = duckdb.connect(f"{ROOT}/db/BFD.duckdb", read_only=True)
df = con.execute("""
  select s.LOCUSTAG, s.ASMID, s.SPECIES, s.STRAIN, s."CLASS" cls, s."ORDER" ord, s."FAMILY" fam, s."GENUS" genus,
         b.complete_pct, a.contig_count, a.N50_bp
  from samples s join busco_genome b using(LOCUSTAG) join asm_stats a using(LOCUSTAG)
  where s."ORDER" in ('Onygenales','Eurotiales','Chaetothyriales')""").df()
ex = set()
for f in glob.glob(f"{ROOT}/docs/coverage/*/exclude_genomes.tsv"):
    ex |= set(pd.read_csv(f, sep="\t").LOCUSTAG)
ex |= EXCL_LOCUS
df["out"] = [sample_tag(a, b) for a, b in zip(df.SPECIES, df.STRAIN)]
base = f"{R}/Fungi_BFD_runs/genome_annotation"
df["prot"] = [f"{base}/{o}/predict_results/{o}.proteins.fa.gz" for o in df.out]
df["cds"] = [f"{base}/{o}/predict_results/{o}.cds-transcripts.fa.gz" for o in df.out]
df["has_files"] = [os.path.exists(p) and os.path.exists(c) for p, c in zip(df.prot, df.cds)]
skip = []
def why(r):
    if r.LOCUSTAG in ex: return "excluded"
    if r.complete_pct < 90: return "busco<90"
    if not r.has_files: return "missing files"
    return ""
df["skip"] = df.apply(why, axis=1)
df[df.skip != ""][["LOCUSTAG", "SPECIES", "ord", "skip"]].to_csv(f"{OUT}/taxa_skipped.tsv", sep="\t", index=False)
pool = df[df.skip == ""].copy()
pool = pool.sort_values(["complete_pct", "contig_count", "LOCUSTAG"], ascending=[False, True, True])

picks = []
def add(r, group, reason):
    picks.append(dict(LOCUSTAG=r.LOCUSTAG, group=group, ORDER=r.ord, FAMILY=r.fam, GENUS=r.genus, SPECIES=r.SPECIES,
                      STRAIN=r.STRAIN, complete_pct=r.complete_pct, contig_count=r.contig_count, out=r.out,
                      prot=r.prot, cds=r.cds, reason=reason))

ony = pool[(pool.ord == "Onygenales") & pool.genus.notna()]
for g, d in ony.groupby("genus", sort=True):
    first = d.iloc[0]
    add(first, "Onygenales", "best genome of genus")
    if len(d) >= EXTRA_MIN:
        d2 = d[(d.SPECIES != first.SPECIES)]
        if len(d2):
            add(d2.iloc[0], "Onygenales", f"second species in genus (pool n={len(d)})")

eu = pool[(pool.ord == "Eurotiales") & pool.genus.notna()]
best_g = eu.groupby("genus", sort=True).head(1)
fam_order = best_g.groupby("fam").size().sort_values(ascending=False).index.tolist()
queues = {f: best_g[best_g.fam == f].sort_values("genus").itertuples() for f in fam_order}
chosen = 0
while chosen < N_EURO and queues:
    for f in list(queues):
        r = next(queues[f], None)
        if r is None:
            del queues[f]; continue
        add(r, "Eurotiales", f"outgroup, family round robin ({f})"); chosen += 1
        if chosen >= N_EURO: break

ch = pool[(pool.ord == "Chaetothyriales") & pool.genus.notna()].groupby("fam", sort=True).head(1)
ch = ch.sort_values(["complete_pct", "LOCUSTAG"], ascending=[False, True]).head(N_CHAETO)
for r in ch.itertuples():
    add(r, "Chaetothyriales", "outgroup, distinct family")

t = pd.DataFrame(picks)
t.to_csv(f"{OUT}/taxa.tsv", sep="\t", index=False)
print(t.groupby("group").size())
print(t[["group", "FAMILY", "GENUS", "SPECIES", "complete_pct", "LOCUSTAG"]].to_string())
print("skipped:", df[df.skip != ""].skip.value_counts().to_dict())
