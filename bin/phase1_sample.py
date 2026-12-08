#!/usr/bin/env python3
"""Choose the Phase 1 intron sample (spec 2026-12-06 Decisions 2-5, 9, 10).
Tier A: phylum-balanced genus representatives from the v0 tree tips (not excluded, in species,
        have gene_info). Phyla with <=25 tips: all. Ascomycota 200 and Basidiomycota 100, allocated
        over classes by sqrt(n) and drawn at random (seed 1). Antarctolithica MAG added by hand.
Tier B (paired): genera with >=1 PASA and >=1 non-PASA annotated genome; up to 3 of each, best busco.
Writes tier_A.tsv, tier_B_paired.tsv, sample_summary.txt. Run with /usr/bin/python3.12.
"""
import argparse, csv, math, os, random, re
import duckdb
ap = argparse.ArgumentParser()
ap.add_argument("--outdir", required=True)
ap.add_argument("--db", default="db/BFD.duckdb")
ap.add_argument("--tree", default="atlas_data/phylo/results/protein/buildtree/fungi_odb10/fasttree/protein-atlas_genus_reps-taxa_1654.fungi_odb10.fasttree.support.treefile")
ap.add_argument("--exclude", default="docs/coverage/2026-12-06/exclude_genomes.tsv")
ap.add_argument("--train", default="docs/training_source/2026-12-07/training_source_by_genome.tsv")
a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
rnd = random.Random(1)
ex = {r["LOCUSTAG"] for r in csv.DictReader(open(a.exclude), delimiter="\t")}
tips = set(re.findall(r"[(,]([A-Z0-9]{8}):", open(a.tree).read()))
con = duckdb.connect(a.db, read_only=True)
sp = {r[0]: r for r in con.execute("""select s.LOCUSTAG, s.PHYLUM, s."CLASS", s.GENUS, s.SPECIES, b.complete_pct
   from species s left join busco_genome b using (LOCUSTAG)""").fetchall()}
hasgi = {r[0] for r in duckdb.connect().execute("select LOCUSTAG from 'docs/coverage/2026-12-06/coverage_long.parquet' where tbl='gene_introns'").fetchall()}
train = {r["LOCUSTAG"]: r["training_class"] for r in csv.DictReader(open(a.train), delimiter="\t")}
elig = [t for t in tips if t in sp and t not in ex and t in hasgi]
by = {}
for t in elig:
    ph = sp[t][1] or "NoPhylum"; by.setdefault(ph, []).append(t)
target = {"Ascomycota": 200, "Basidiomycota": 100}
A = []
for ph, ts in by.items():
    if ph in target and len(ts) > target[ph]:
        byc = {}
        for t in ts: byc.setdefault(sp[t][2] or "NoClass", []).append(t)
        w = {c: math.sqrt(len(v)) for c, v in byc.items()}; z = sum(w.values())
        for c, v in byc.items():
            k = min(len(v), max(1, round(target[ph] * w[c] / z)))
            A += rnd.sample(sorted(v), k)
    else:
        A += ts
# Antarctolithica MAGs: genus empty in species, so not tips
ant = sorted([r for r in con.execute("""select s.LOCUSTAG, s.PHYLUM, s."CLASS", s.GENUS, s.SPECIES, b.complete_pct from species s
   left join busco_genome b using (LOCUSTAG) where s.SPECIES ilike '%antarctolithica%'""").fetchall()
   if r[0] not in ex and r[0] in hasgi], key=lambda r: -(r[5] or 0))
if ant: A.append(ant[0][0]); sp[ant[0][0]] = ant[0]
with open(os.path.join(a.outdir, "tier_A.tsv"), "w") as f:
    f.write("LOCUSTAG\tPHYLUM\tCLASS\tGENUS\tSPECIES\tbusco_complete\ttraining_class\tnote\n")
    for t in A:
        r = sp[t]; note = "antarctolithica_manual" if ant and t == ant[0][0] else ""
        f.write("\t".join(str(x) if x is not None else "" for x in (t, r[1], r[2], r[3], r[4], r[5], train.get(t, ""), note)) + "\n")
# Tier B paired
g = {}
for t, r in sp.items():
    if t in ex or t not in hasgi or not r[3]: continue
    g.setdefault(r[3], []).append(t)
B = []
for gen, ts in g.items():
    pa = sorted([t for t in ts if train.get(t) == "PASA"], key=lambda t: -(sp[t][5] or 0))[:3]
    npa = sorted([t for t in ts if train.get(t) and train.get(t) != "PASA"], key=lambda t: -(sp[t][5] or 0))[:3]
    if pa and npa:
        B += [(t, "PASA", gen) for t in pa] + [(t, train[t], gen) for t in npa]
with open(os.path.join(a.outdir, "tier_B_paired.tsv"), "w") as f:
    f.write("LOCUSTAG\tPHYLUM\tCLASS\tGENUS\tSPECIES\tbusco_complete\ttraining_class\n")
    for t, cl, gen in B:
        r = sp[t]; f.write("\t".join(str(x) if x is not None else "" for x in (t, r[1], r[2], r[3], r[4], r[5], cl)) + "\n")
pc = {}
for t in A: pc[sp[t][1]] = pc.get(sp[t][1], 0) + 1
bp = {}
for t, cl, gen in B: bp.setdefault(sp[t][1], set()).add(gen)
with open(os.path.join(a.outdir, "sample_summary.txt"), "w") as f:
    f.write(f"eligible tips: {len(elig)} of {len(tips)}\nTier A: {len(A)}\n" + "".join(f"  {k}: {v}\n" for k, v in sorted(pc.items(), key=lambda x: -x[1])))
    f.write(f"Tier B paired: {len(B)} genomes in {len({gen for _,_,gen in B})} genera\n" + "".join(f"  {k}: {len(v)} genera\n" for k, v in sorted(bp.items(), key=lambda x: -len(x[1]))))
print(open(os.path.join(a.outdir, "sample_summary.txt")).read())
