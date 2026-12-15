#!/usr/bin/env python3
"""Phase 2 gate follow-ups, window builder (spec section "Phase 2 gate follow-ups: fixed rules", 2026-12-14).
Builds (a) F4 windows: 5' window = intron positions 0..59 and 3' window = last 60 nt, for the same intron ids as the gate;
(b) F1 windows: intergenic 60-nt windows (>=200 nt from any gene model, random strand), same count per genome as the gate intron windows.
Output parquet (genome, kind ['w5'|'w3'|'inter'], id, seq). Also writes <out>.inter_log.tsv. Run with /usr/bin/python3.12."""
import argparse, csv, gzip, os, zlib
import duckdb, pyarrow as pa, pyarrow.parquet as pq
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
rc = lambda s: s.translate(COMP)[::-1]
def read_fasta(path):
    d, name, buf = {}, None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == ">":
                if name is not None: d[name] = "".join(buf).upper()
                name = line[1:].split()[0]; buf = []
            else: buf.append(line.strip())
    if name is not None: d[name] = "".join(buf).upper()
    return d
R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs"
ap = argparse.ArgumentParser()
ap.add_argument("--gate-windows", default=f"{R}/analysis/intron_survey/2026-12-11/gate_windows.parquet")
ap.add_argument("--introns", default=f"{R}/analysis/intron_survey/2026-12-08/cut/introns_AB.parquet")
ap.add_argument("--genes", default=f"{R}/tables/gene_info.parquet")
ap.add_argument("--genomes", required=True); ap.add_argument("--dna", default=f"{R}/input/dna")
ap.add_argument("--out", required=True); ap.add_argument("--margin", type=int, default=200)
ap.add_argument("--min-genome", type=int, default=20); ap.add_argument("--limit-genomes", type=int, default=0)
ap.add_argument("--tmp", default=os.environ.get("SCRATCH", "/tmp"))
a = ap.parse_args()
G = {r["LOCUSTAG"]: r["out"] for r in csv.DictReader(open(a.genomes), delimiter="\t")}
con = duckdb.connect(); con.execute(f"set threads=2; set memory_limit='6GB'; set temp_directory='{a.tmp}'")
con.execute(f"create temp table gi as select genome g, id from read_parquet('{a.gate_windows}') where kind='intron'")
if a.limit_genomes:
    keep = [r[0] for r in con.execute("select distinct g from gi order by g limit ?", [a.limit_genomes]).fetchall()]
    con.execute("delete from gi where g not in (select unnest(?))", [keep])
schema = pa.schema([("genome", pa.string()), ("kind", pa.string()), ("id", pa.string()), ("seq", pa.string())])
w = pq.ParquetWriter(a.out, schema, compression="zstd")
# F4: masked-region windows for the same intron ids
t = con.execute(f"""select i.genome g, i.intron_id id, substr(i.seq,1,60) w5, substr(i.seq,i.len-59,60) w3
  from read_parquet('{a.introns}') i join gi on gi.id=i.intron_id and gi.g=i.genome""").fetch_arrow_table()
for col, kind in (("w5", "w5"), ("w3", "w3")):
    w.write_table(pa.table({"genome": t["g"], "kind": pa.array([kind]*t.num_rows), "id": t["id"], "seq": t[col]}, schema=schema))
print("masked windows", t.num_rows, flush=True)
# F1: intergenic windows
con.execute("create temp table gn as select g, count(*) n from gi group by g")
con.execute(f"""create temp table ge as select LOCUSTAG g, chrom, start, "end" from read_parquet('{a.genes}')
  where LOCUSTAG in (select g from gn)""")
log = open(a.out + ".inter_log.tsv", "w"); log.write("genome\tn_introns\tn_gaps\tn_inter_windows\n")
for g, n in con.execute("select g, n from gn order by g").fetchall():
    p = os.path.join(a.dna, f"{G[g]}.scaffolds.fa.gz")
    if not os.path.exists(p): log.write(f"{g}\t{n}\t0\t0\n"); continue
    sc = read_fasta(p); by = {}
    for chrom, s, e in con.execute("select chrom, start, \"end\" from ge where g=? order by chrom, start", [g]).fetchall():
        by.setdefault(chrom, []).append((s, e))
    gaps = []
    for chrom, seq in sc.items():
        # merge gene intervals, then take gaps with the margin on both sides (1-based, inclusive)
        cur = 1 - a.margin - 1; ivs = by.get(chrom, [])
        pos = 1 - a.margin  # so the first gap can start at base 1 (no gene to the left)
        last_end = None
        for s, e in sorted(ivs):
            lo = 1 if last_end is None else last_end + a.margin + 1
            hi = s - a.margin - 1
            if hi - lo + 1 >= 60: gaps.append((chrom, lo, hi))
            last_end = e if last_end is None else max(last_end, e)
        lo = 1 if last_end is None else last_end + a.margin + 1
        hi = len(seq)
        if hi - lo + 1 >= 60: gaps.append((chrom, lo, hi))
    gaps.sort(key=lambda x: zlib.crc32(f"{g}:{x[0]}:{x[1]}".encode()))
    cols = {"genome": [], "kind": [], "id": [], "seq": []}
    for chrom, lo, hi in gaps[:n]:
        key = f"{g}:{chrom}:{lo}"; L = hi - lo + 1
        off = zlib.crc32(("o" + key).encode()) % (L - 59)
        x = sc[chrom][lo - 1 + off: lo - 1 + off + 60]
        if zlib.crc32(("s" + key).encode()) % 2: x = rc(x)
        if len(x) == 60:
            cols["genome"].append(g); cols["kind"].append("inter"); cols["id"].append(f"{g}|{chrom}|{lo+off}"); cols["seq"].append(x)
    if cols["id"]: w.write_table(pa.table(cols, schema=schema))
    log.write(f"{g}\t{n}\t{len(gaps)}\t{len(cols['id'])}\n"); log.flush()
w.close(); print("done")
