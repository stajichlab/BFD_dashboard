#!/usr/bin/env python3
"""IDR data-freeze audit (read-only). Writes a manifest and the recounted coverage lists."""
import argparse, csv, gzip, sys
from datetime import datetime, timezone
from pathlib import Path
import duckdb

BFD = Path("/bigdata/stajichlab/shared/projects/BFD")
AP = argparse.ArgumentParser()
AP.add_argument("--tables", default=str(BFD / "Fungi_BFD_runs/tables"))
AP.add_argument("--aiupred", default=str(BFD / "Fungi_BFD_runs/results/function/aiupred"))
AP.add_argument("--out", required=True)
AP.add_argument("--count-rows", action="store_true")
A = AP.parse_args()

out = Path(A.out); out.mkdir(parents=True, exist_ok=True)
tables, aiupred = Path(A.tables), Path(A.aiupred)
con = duckdb.connect()
con.sql("SET threads TO 8")

gi = tables / "gene_info.parquet"
types = con.sql(f"SELECT gene_type, count(*) FROM read_parquet('{gi}') GROUP BY 1 ORDER BY 2 DESC").fetchall()
print("gene_type values:", types[:8], flush=True)
coding = {r[0] for r in con.sql(
    f"SELECT DISTINCT LOCUSTAG FROM read_parquet('{gi}') WHERE gene_type = 'protein_coding'").fetchall()}
if not coding:   # fall back to every gene_type if the label differs
    coding = {r[0] for r in con.sql(f"SELECT DISTINCT LOCUSTAG FROM read_parquet('{gi}')").fetchall()}
    print("WARNING: no 'protein_coding' rows; using every LOCUSTAG", flush=True)
print(f"coding genomes: {len(coding):,}", flush=True)

sm = tables / "idp_summary.parquet"
rows_in_table = dict(con.sql(
    f"SELECT species_prefix, count(*) FROM read_parquet('{sm}') GROUP BY 1").fetchall())
table_mtime = sm.stat().st_mtime
print(f"genomes in idp_summary: {len(rows_in_table):,}", flush=True)

files = {}
for p in aiupred.glob("*/*.idp_summary.csv.gz"):
    st = p.stat()
    files[p.name.split(".")[0]] = (p, st.st_mtime, st.st_size)
print(f"summary files on disk: {len(files):,}", flush=True)

def rowcount(p):
    if not A.count_rows:
        return ""
    with gzip.open(p, "rt") as fh:
        return max(0, sum(1 for _ in fh) - 1)

iso = lambda t: datetime.fromtimestamp(t, timezone.utc).isoformat(timespec="seconds")
no_output, not_merged, empty_output = [], [], []
with (out / "manifest.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["species_prefix","has_file","file_mtime","file_bytes","file_rows",
                "rows_in_idp_summary","state"])
    for g in sorted(coding):
        f = files.get(g); n_tab = rows_in_table.get(g, 0)
        if f is None:
            no_output.append(g); w.writerow([g,0,"","","",n_tab,"no_output"]); continue
        p, mt, sz = f
        nrow = rowcount(p)
        if nrow == 0:
            state = "empty_output"; empty_output.append(g)
        elif n_tab == 0 or mt > table_mtime:
            state = "not_merged"; not_merged.append(g)
        else:
            state = "merged"
        w.writerow([g,1,iso(mt),sz,nrow,n_tab,state])

for name, rows in [("no_output.txt",no_output),("not_merged.txt",not_merged),
                   ("empty_output.txt",empty_output)]:
    (out / name).write_text("".join(f"{g}\n" for g in rows))

with (out / "summary.txt").open("w") as fh:
    for pq in (tables/"idp.parquet", sm):
        st = pq.stat(); print(f"{pq}  {st.st_size:,} bytes  mtime {iso(st.st_mtime)}", file=fh)
    print(f"protein-coding genomes (gene_info): {len(coding):,}", file=fh)
    print(f"  with an AIUPred summary file:      {sum(1 for g in coding if g in files):,}", file=fh)
    print(f"  with rows in idp_summary:          {sum(1 for g in coding if rows_in_table.get(g)):,}", file=fh)
    print(f"  no output file at all:             {len(no_output):,}", file=fh)
    print(f"  output present, not merged:        {len(not_merged):,}", file=fh)
    print(f"  output present, empty:             {len(empty_output):,}"
          f"{'' if A.count_rows else '  (not counted)'}", file=fh)
    print(f"  files for genomes not in gene_info:{len(set(files)-coding):,}", file=fh)
print((out/"summary.txt").read_text())
