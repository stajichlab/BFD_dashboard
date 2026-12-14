#!/usr/bin/env python3
"""Audit which genomes need cleanup (retired, replaced, suppressed) or are incomplete.

Inputs: Fungi_BFD_runs samples.csv, tables/species.parquet, suppress.txt, version-update CSVs,
genome_annotation/predict_skipped_too_small.tsv, and coverage_long.parquet from genome_table_coverage.py.
Reads files only. Stats about 25,000 predict_results paths; never lists genome_annotation/.
Writes TSVs into --outdir:
  A_replaced_versions.tsv   old->new assembly pairs and whether species/samples/tables still hold the old one
  B_suppressed_in_species.tsv  suppress.txt ASMIDs that are still rows in species
  C_orphan_table_keys.tsv   genome keys found in result tables that are not in species (per table)
  D_no_gene_models.tsv      species with no gene_info rows, classified by cause
  E_summary.tsv             counts per class
"""
import argparse, csv, glob, os, re
import duckdb

ap = argparse.ArgumentParser()
ap.add_argument("--runs", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs")
ap.add_argument("--coverage", required=True, help="coverage_long.parquet")
ap.add_argument("--outdir", required=True)
a = ap.parse_args()
R = a.runs
os.makedirs(a.outdir, exist_ok=True)
c = duckdb.connect()
c.execute(f"create table sp as select * from '{R}/tables/species.parquet'")
c.execute(f"create table cov as select * from '{a.coverage}'")
c.execute(f"create table asm as select distinct ASMID, annotation_status from '{R}/tables/asm_stats.parquet'")
c.execute(f"create table sm as select * from read_csv('{R}/samples.csv',header=true,all_varchar=true)")

def tsv(name, sql):
    c.execute(f"copy ({sql}) to '{a.outdir}/{name}' (delimiter '\t', header true)")
    return c.execute(f"select count(*) from read_csv('{a.outdir}/{name}',delim='\t',header=true)").fetchone()[0]

summary = []

# ---- A: replaced versions -------------------------------------------------
pairs = []  # (old_asmid, new_asmid, source)
mf = f"{R}/genome_annotation_quarantine_superseded_asm_20261127/MANIFEST.tsv.restored_20261127"
if os.path.exists(mf):
    for r in csv.DictReader(open(mf), delimiter="\t"):
        pairs.append((r["old_asmid"], r["new_asmid"], "quarantine_20261127"))
for f, src in ((f"{R}/samples_version_updates_20261127.csv", "version_updates_20261127"),
               (f"{R}/do_annotation_wave3/samples_wave3_replaced_versions.csv", "wave3_replaced")):
    if os.path.exists(f):
        for r in csv.DictReader(open(f)):
            pairs.append((None, r["ASMID"], src))
# Also detect any root whose samples.csv version is older than a version named in those files.
root = lambda x: re.match(r"(GC[AF]_\d+)\.(\d+)", x or "")
c.execute("create table pairs(old_asmid varchar, new_asmid varchar, src varchar)")
c.executemany("insert into pairs values (?,?,?)", pairs)
sql_a = f"""
with p as (
  select distinct new_asmid, any_value(old_asmid) old_asmid, string_agg(distinct src, ',') src from pairs group by 1),
pr as (select *, regexp_extract(new_asmid,'^(GC[AF]_[0-9]+)\\.',1) root from p),
spr as (select ASMID, LOCUSTAG, regexp_extract(ASMID,'^(GC[AF]_[0-9]+)\\.',1) root from sp)
select pr.root, pr.old_asmid, pr.new_asmid, pr.src,
       spr.ASMID as asmid_in_species, spr.LOCUSTAG,
       (spr.ASMID = pr.new_asmid) as species_has_new,
       (select count(distinct tbl) from cov where cov.LOCUSTAG = spr.LOCUSTAG) as n_tables_with_data
from pr left join spr using(root) order by species_has_new, root"""
n = tsv("A_replaced_versions.tsv", sql_a)
nold = c.execute(f"select count(*) from ({sql_a}) where not coalesce(species_has_new,false)").fetchone()[0]
summary.append(("A replaced assemblies listed", n)); summary.append(("A  still on the old ASMID in species", nold))

# ---- B: suppressed genomes still in species -------------------------------
c.execute("create table sup(ASMID varchar, reason varchar)")
rows = []
for l in open(f"{R}/suppress.txt"):
    l = l.strip()
    if l and not l.startswith("#"):
        k, _, why = l.partition(",")
        rows.append((k.strip(), why.strip()))
c.executemany("insert into sup values (?,?)", rows)
sql_b = """select sp.LOCUSTAG, sp.ASMID, sp.SPECIES, sup.reason, asm.annotation_status,
  (select count(distinct tbl) from cov where cov.LOCUSTAG=sp.LOCUSTAG) n_tables_with_data
  from sup join sp using(ASMID) left join asm using(ASMID) order by n_tables_with_data desc, ASMID"""
n = tsv("B_suppressed_in_species.tsv", sql_b)
summary.append(("B suppress.txt entries", len(rows))); summary.append(("B  still rows in species", n))
summary.append(("B  of those with data in a result table", c.execute(f"select count(*) from ({sql_b}) where n_tables_with_data>0").fetchone()[0]))

# ---- C: orphan keys in result tables --------------------------------------
sql_c = """select tbl, LOCUSTAG as key,
  case when regexp_matches(LOCUSTAG,'^F[0-9A-F]{7}$') then 'locustag_not_in_species' else 'non_locustag_key' end kind
  from (select distinct tbl, LOCUSTAG from cov anti join sp using(LOCUSTAG)) order by tbl, kind, key"""
n = tsv("C_orphan_table_keys.tsv", sql_c)
summary.append(("C orphan (table,key) pairs", n))
for k, v in c.execute(f"select kind, count(distinct key) from ({sql_c}) group by 1").fetchall():
    summary.append((f"C  distinct {k}", v))

# ---- D: species without gene models, by cause -----------------------------
skip = {}
sk = f"{R}/genome_annotation/predict_skipped_too_small.tsv"
if os.path.exists(sk):
    for r in csv.DictReader(open(sk), delimiter="\t"):
        skip[r["locustag"]] = r["reason"]
supset = {r[0] for r in rows}

def clean_strain(s):
    s = (s or "").strip().replace("'", "").replace('"', "").split(";")[0].strip().replace(":", " ")
    s = re.sub(r"^\s*\*+", "", s); s = re.sub(r"\*+\s*$", "", s); s = re.sub(r"\s*\*+\s*", "-", s)
    return re.sub(r"[&`$|<>()]+", " ", s).strip()
def out_name(species, strain):
    sp = (species or "").strip().replace("'", "").replace('"', "")
    return re.sub(r"[\s/#\[\]?{}]+", "_", "_".join(x for x in (sp, clean_strain(strain)) if x))

c.execute("create table pending as select sp.LOCUSTAG, sp.ASMID, sm.SPECIES, sm.STRAIN, sp.PHYLUM, asm.annotation_status from sp join sm using(ASMID) left join asm using(ASMID) where sp.LOCUSTAG not in (select LOCUSTAG from cov where tbl='gene_info')")
out_rows = []
for loc, asmid, sps, strain, phy, st in c.execute("select * from pending").fetchall():
    o = out_name(sps, strain)
    d = f"{R}/genome_annotation/{o}"
    pr = f"{d}/predict_results/{o}"
    has_gff = os.path.exists(pr + ".gff3.gz") or os.path.exists(pr + ".gff3")
    has_prot = os.path.exists(pr + ".proteins.fa.gz") or os.path.exists(pr + ".proteins.fa")
    if asmid in supset: cause = "suppressed"
    elif loc in skip: cause = "skipped_too_small:" + skip[loc]
    elif os.path.exists(f"{d}/{o}.predict.skipped_too_small"): cause = "skipped_too_small:marker_only"
    elif has_gff and has_prot: cause = "predicted_but_not_in_tables"
    elif os.path.isdir(d): cause = "folder_without_predict_results"
    else: cause = "no_folder"
    out_rows.append((loc, asmid, o, phy, st, cause, int(has_gff), int(has_prot)))
with open(f"{a.outdir}/D_no_gene_models.tsv", "w") as f:
    f.write("LOCUSTAG\tASMID\tout\tPHYLUM\tannotation_status\tcause\thas_gff3\thas_proteins\n")
    for r in out_rows: f.write("\t".join(map(str, r)) + "\n")
summary.append(("D species with no gene_info rows", len(out_rows)))
from collections import Counter
for k, v in sorted(Counter(r[5].split(":")[0] if r[5].startswith("skipped") else r[5] for r in out_rows).items(), key=lambda x: -x[1]):
    summary.append((f"D  {k}", v))
for k, v in sorted(Counter(r[5] for r in out_rows if r[5].startswith("skipped")).items(), key=lambda x: -x[1]):
    summary.append((f"D    {k}", v))

with open(f"{a.outdir}/E_summary.tsv", "w") as f:
    f.write("item\tcount\n")
    for k, v in summary: f.write(f"{k}\t{v}\n")
for k, v in summary: print(f"{v:>8}  {k}")
