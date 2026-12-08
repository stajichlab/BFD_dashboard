#!/usr/bin/env python3
"""Per-table genome coverage of the BFD parquet tables.

For each parquet table in TABLES, find the genome key column (species_prefix, LOCUSTAG, or ASMID),
count distinct genomes, and compare with species.parquet and with the genomes whose
asm_stats.annotation_status is 'annotated'. Writes into OUTDIR:
  coverage_long.parquet   one row per (table, LOCUSTAG) present
  coverage_summary.tsv    one row per table: n genomes, n annotated genomes covered, n missing, n extra
  coverage_missing.tsv    annotated genomes missing from each table (table, LOCUSTAG, ASMID, taxonomy)
Read-only on the tables. Large tables take minutes each.
"""
import argparse, glob, os, sys, time
import duckdb

ap = argparse.ArgumentParser()
ap.add_argument("--tables", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables")
ap.add_argument("--outdir", required=True)
ap.add_argument("--tmp", default=os.environ.get("SCRATCH", "/tmp"))
ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 8)))
ap.add_argument("--only", nargs="*", help="restrict to these table names")
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)

con = duckdb.connect()
con.execute(f"PRAGMA threads={a.threads}")
con.execute(f"PRAGMA temp_directory='{a.tmp}'")
con.execute("PRAGMA memory_limit='24GB'")
T = a.tables
con.execute(f"CREATE TABLE sp AS SELECT ASMID, LOCUSTAG, PHYLUM, CLASS, \"ORDER\" AS ORD, GENUS, SPECIES FROM '{T}/species.parquet'")
con.execute(f"CREATE TABLE asm AS SELECT DISTINCT ASMID, annotation_status FROM '{T}/asm_stats.parquet'")
n_sp = con.execute("select count(*) from sp").fetchone()[0]
con.execute("CREATE TABLE expected AS SELECT sp.* FROM sp JOIN asm USING(ASMID) WHERE asm.annotation_status='annotated'")
n_exp = con.execute("select count(*) from expected").fetchone()[0]
print(f"species={n_sp} annotated(expected)={n_exp}", flush=True)
print(con.execute("select annotation_status, count(*) from asm group by 1 order by 2 desc").fetchall(), flush=True)

# table name -> file list. Directory tables (swissprot_hits/) are included as globs.
targets = {}
for f in sorted(glob.glob(f"{T}/*.parquet")):
    targets[os.path.basename(f)[:-8]] = f
for d in sorted(glob.glob(f"{T}/*/")):
    if glob.glob(d + "*.parquet"):
        targets[os.path.basename(d.rstrip("/"))] = d + "*.parquet"
skip = {"species", "samples", "asm_stats"}
rows, first = [], True
for name, path in targets.items():
    if name in skip or (a.only and name not in a.only):
        continue
    if ".bak" in name or "pre_tol" in name:
        continue
    cols = [r[0] for r in con.execute(f"describe select * from read_parquet('{path}')").fetchall()]
    lower = {c.lower(): c for c in cols}
    key = next((lower[k] for k in ("species_prefix", "locustag", "asmid") if k in lower), None)
    expr = None
    if key is None:
        # Gene-level tables carry IDs like F0000039_000001-T1; the genome is the part before the first '_'.
        idc = next((lower[k] for k in ("gene_id", "transcript_id", "protein_id", "cds_id", "exon_id", "intron_id") if k in lower), None)
        if idc:
            key, expr = idc, f"split_part({idc}, '_', 1)"
    if key is None:
        print(f"{name}: no genome key in {cols[:8]}; skipped", flush=True)
        rows.append((name, None, None, None, None, None, None))
        continue
    t0 = time.time()
    sel = f"SELECT DISTINCT {expr or key} AS k FROM read_parquet('{path}')"
    if key.lower() == "asmid":
        q = f"SELECT sp.LOCUSTAG FROM ({sel}) x JOIN sp ON sp.ASMID=x.k"
    else:
        q = f"SELECT k AS LOCUSTAG FROM ({sel})"
    con.execute(f"CREATE OR REPLACE TEMP TABLE present AS {q}")
    n_pres, n_cov, n_extra = con.execute(
        "select (select count(*) from present),"
        " (select count(*) from present p join expected e using(LOCUSTAG)),"
        " (select count(*) from present p anti join sp using(LOCUSTAG))").fetchone()
    if first:
        con.execute(f"CREATE TABLE long AS SELECT '{name}' AS tbl, LOCUSTAG FROM present"); first = False
    else:
        con.execute(f"INSERT INTO long SELECT '{name}', LOCUSTAG FROM present")
    con.execute(f"CREATE OR REPLACE TEMP TABLE miss AS SELECT '{name}' AS tbl, e.LOCUSTAG, e.ASMID, e.PHYLUM, e.CLASS, e.ORD, e.GENUS, e.SPECIES "
                f"FROM expected e ANTI JOIN present p USING(LOCUSTAG)")
    if os.path.exists(f"{a.outdir}/coverage_missing.tsv"):
        con.execute(f"COPY miss TO '{a.outdir}/coverage_missing.tsv.part' (DELIMITER '\t', HEADER false)")
        with open(f"{a.outdir}/coverage_missing.tsv", "a") as o, open(f"{a.outdir}/coverage_missing.tsv.part") as i:
            o.write(i.read())
        os.remove(f"{a.outdir}/coverage_missing.tsv.part")
    else:
        con.execute(f"COPY miss TO '{a.outdir}/coverage_missing.tsv' (DELIMITER '\t', HEADER true)")
    rows.append((name, (key + " (prefix)") if expr else key, n_pres, n_cov, n_exp - n_cov, n_extra, round(time.time() - t0, 1)))
    print(f"{name}: key={key} genomes={n_pres} annotated_covered={n_cov}/{n_exp} missing={n_exp-n_cov} not_in_species={n_extra} ({time.time()-t0:.0f}s)", flush=True)

con.execute(f"COPY long TO '{a.outdir}/coverage_long.parquet' (FORMAT parquet, COMPRESSION zstd)")
with open(f"{a.outdir}/coverage_summary.tsv", "w") as o:
    o.write("table\tkey\tn_genomes\tannotated_covered\tannotated_missing\tnot_in_species\tseconds\n")
    for r in rows:
        o.write("\t".join("" if x is None else str(x) for x in r) + "\n")
print("done", flush=True)
