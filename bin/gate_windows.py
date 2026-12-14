#!/usr/bin/env python3
"""Build the 60-nt windows for the Phase 2 gate (spec section "Phase 2 gate: fixed values").
Intron windows : introns_AB.parquet, len >= 132, <= --per-genome per genome by hash(intron_id), seq[12:72].
Control windows: CDS segments >= 60 nt from the same genomes, same count per genome, by hash(cds_id), offset by hash,
                 strand-corrected, cut from the scaffolds.
Output: <out> parquet (genome, kind ['intron'|'cds'], id, seq). Run with /usr/bin/python3.12."""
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
ap.add_argument("--introns", default=f"{R}/analysis/intron_survey/2026-12-08/cut/introns_AB.parquet")
ap.add_argument("--genomes", required=True); ap.add_argument("--cds", default=f"{R}/tables/gene_CDS.parquet")
ap.add_argument("--dna", default=f"{R}/input/dna"); ap.add_argument("--out", required=True)
ap.add_argument("--per-genome", type=int, default=100); ap.add_argument("--min-genome", type=int, default=20)
ap.add_argument("--limit-genomes", type=int, default=0)
ap.add_argument("--tmp", default=os.environ.get("SCRATCH", "/tmp"))
a = ap.parse_args()
G = {r["LOCUSTAG"]: r["out"] for r in csv.DictReader(open(a.genomes), delimiter="\t")}
if a.limit_genomes: G = dict(list(G.items())[:a.limit_genomes])
con = duckdb.connect(); con.execute(f"set threads=2; set memory_limit='6GB'; set temp_directory='{a.tmp}'")
con.execute("create temp table gl(g varchar)"); con.executemany("insert into gl values (?)", [(g,) for g in G])
con.execute(f"""create temp table iw as select * from (select genome g, intron_id id, substr(seq,13,60) seq,
  row_number() over (partition by genome order by hash(intron_id)) rn from read_parquet('{a.introns}')
  where len>=132 and genome in (select g from gl)) where rn<={a.per_genome}""")
con.execute(f"create temp table gn as select g, count(*) n from iw group by g having count(*)>={a.min_genome}")
ischema = pa.schema([("genome", pa.string()), ("kind", pa.string()), ("id", pa.string()), ("seq", pa.string())])
w = pq.ParquetWriter(a.out, ischema, compression="zstd")
t = con.execute("select iw.g, id, seq from iw join gn on iw.g=gn.g").fetch_arrow_table()
w.write_table(pa.table({"genome": t["g"], "kind": pa.array(["intron"]*t.num_rows), "id": t["id"], "seq": t["seq"]}, schema=ischema))
stat = open(a.out + ".control_log.tsv", "w"); stat.write("genome\tn_introns\tn_cds_windows\n")
# one scan of gene_CDS for all genomes in the gate set: keep the first n rows per genome by hash(cds_id)
con.execute(f"""create temp table cw as select * from (select split_part(transcript_id,'_',1) g, cds_id, chrom, start, "end", strand,
  row_number() over (partition by split_part(transcript_id,'_',1) order by hash(cds_id)) rn
  from read_parquet('{a.cds}') where "end"-start+1>=60 and split_part(transcript_id,'_',1) in (select g from gn)) x
  join gn using(g) where rn<=n""")
for g, n in con.execute("select g, n from gn order by g").fetchall():
    p = os.path.join(a.dna, f"{G[g]}.scaffolds.fa.gz")
    if not os.path.exists(p): stat.write(f"{g}\t{n}\t0\n"); continue
    rows = con.execute('select cds_id, chrom, start, "end", strand from cw where g=?', [g]).fetchall()
    sc = read_fasta(p); cols = {"genome": [], "kind": [], "id": [], "seq": []}
    for cid, chrom, s, e, strand in rows:
        L = e - s + 1; off = zlib.crc32(cid.encode()) % (L - 59)
        c = sc.get(chrom)
        if c is None: continue
        if strand == -1: x = rc(c[s-1:e])[off:off+60]
        else: x = c[s-1:e][off:off+60]
        if len(x) == 60: cols["genome"].append(g); cols["kind"].append("cds"); cols["id"].append(cid); cols["seq"].append(x)
    if cols["id"]: w.write_table(pa.table(cols, schema=ischema))
    stat.write(f"{g}\t{n}\t{len(cols['id'])}\n"); stat.flush()
w.close(); print("done")
