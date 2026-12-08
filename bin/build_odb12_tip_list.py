#!/usr/bin/env python3
"""Tip list for the odb12 reference tree build (spec 2026-12-07 Decisions).
Tips = v0 genus representatives (1,654, 2026-11-08)
       - excluded genomes (replaced by the best non-excluded genome of the same genus)
       + a PASA-trained second tip for each genus that has a PASA genome and whose representative is not PASA
       + the best-BUSCO Antarctolithica MAG (genus empty in species).
Outgroups are added later (not here; needs a download that the user must approve).
No BUSCO floor. Tips are flagged low_busco (<30%). Output: tips.tsv, tips_summary.txt.
Run with /usr/bin/python3.12 from the repo root.
"""
import csv, os, sys
import duckdb
OUT = sys.argv[1] if len(sys.argv) > 1 else "atlas_data/phylo_odb12"
os.makedirs(OUT, exist_ok=True)
ex = {r["LOCUSTAG"] for r in csv.DictReader(open("docs/coverage/2026-12-06/exclude_genomes.tsv"), delimiter="\t")}
train = {r["LOCUSTAG"]: r for r in csv.DictReader(open("docs/training_source/2026-12-07/training_source_by_genome.tsv"), delimiter="\t")}
reps = list(csv.DictReader(open("atlas_data/phylo/genus_representatives.tsv"), delimiter="\t"))
con = duckdb.connect("db/BFD.duckdb", read_only=True)
sp = {r[0]: r for r in con.execute("""select s.LOCUSTAG, s.PHYLUM, s."CLASS", s.GENUS, s.SPECIES, b.complete_pct, s.ASMID
   from species s left join busco_genome b using (LOCUSTAG)""").fetchall()}
hasgi = {r[0] for r in duckdb.connect().execute("select LOCUSTAG from 'docs/coverage/2026-12-06/coverage_long.parquet' where tbl='gene_introns'").fetchall()}
def pep(t):
    o = train[t]["out"] if t in train else None
    p = f"/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input/pep/{o}.proteins.fa.gz" if o else ""
    return p if p and os.path.exists(p) else ""
tips = []; seen = set()
def add(t, role, genus, note=""):
    if t in seen: return
    seen.add(t); r = sp.get(t)
    tips.append(dict(LOCUSTAG=t, role=role, GENUS=genus or (r[3] if r else ""), PHYLUM=r[1] if r else "", CLASS=r[2] if r else "",
                     busco_complete=(r[5] if r and r[5] is not None else ""), low_busco=int(bool(r and r[5] is not None and r[5] < 30)),
                     training_class=train.get(t, {}).get("training_class", ""), pep_path=pep(t), note=note))
repl = []
for r in reps:
    t = r["LOCUSTAG"]
    if t in ex or t not in sp:
        # replacement: best non-excluded genome of the genus with gene models
        cand = sorted([x for x in sp.values() if x[3] == r["GENUS"] and x[0] not in ex and x[0] in hasgi and pep(x[0])], key=lambda x: -(x[5] or 0))
        if cand: add(cand[0][0], "genus_rep_replacement", r["GENUS"], f"replaces {t} (excluded or not in species)"); repl.append((t, cand[0][0]))
        continue
    add(t, "genus_rep", r["GENUS"])
genus_has = {x["GENUS"]: x for x in tips if x["role"].startswith("genus_rep")}
second = 0
bygenus = {}
for t, r in train.items():
    if r["training_class"] == "PASA" and t in sp and t not in ex and t in hasgi and sp[t][3]:
        bygenus.setdefault(sp[t][3], []).append(t)
for gen, ts in bygenus.items():
    rep = genus_has.get(gen)
    if rep is None or rep["training_class"] == "PASA": continue
    ts = [t for t in ts if pep(t)]
    if ts:
        best = max(ts, key=lambda t: sp[t][5] or 0); add(best, "pasa_second", gen); second += 1
ant = sorted([r for r in con.execute("""select s.LOCUSTAG from species s where s.SPECIES ilike '%antarctolithica%'""").fetchall()
              if r[0] not in ex and r[0] in hasgi and pep(r[0])], key=lambda r: -(sp[r[0]][5] or 0))
if ant: add(ant[0][0], "antarctolithica", "Antarctolithica", "genus empty in species; added by hand")
cols = list(tips[0].keys())
with open(os.path.join(OUT, "tips.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(tips)
nopep = [t["LOCUSTAG"] for t in tips if not t["pep_path"]]
roles = {}
for t in tips: roles[t["role"]] = roles.get(t["role"], 0) + 1
with open(os.path.join(OUT, "tips_summary.txt"), "w") as f:
    f.write(f"tips: {len(tips)}\nroles: {roles}\nreplacements: {repl}\nlow_busco(<30): {sum(t['low_busco'] for t in tips)}\ntips without a proteome file: {len(nopep)} {nopep[:10]}\n")
print(open(os.path.join(OUT, "tips_summary.txt")).read())
