#!/usr/bin/env python3
"""Cut intron sequence from the scaffolds using gene_introns coordinates, and run the Phase 0 gate.
Input : --genomes TSV with LOCUSTAG and out (genome folder name); gene_introns.parquet.
        Scaffolds: Fungi_BFD_runs/input/dna/<out>.scaffolds.fa.gz
Sampling: at most --max-per-genome introns per genome, chosen by hash(intron_id) (reproducible).
Output: <outdir>/introns_<name>.parquet (intron_id, genome, seq, splice_5, splice_3, strand, len, intron_number,
        n_in_transcript, codon_frame, GC_content, transcript_id), <outdir>/gate_<name>.tsv (per genome).
Gate  : for each intron, the first 2 nt of the (strand-corrected) cut sequence must equal splice_5 and the last
        2 nt must equal splice_3. Coordinates are tried as 1-based closed (start-1:end). The off-by-one
        variants are counted too, to detect a convention error. Run with /usr/bin/python3.12.
"""
import argparse, csv, gzip, os, sys
import duckdb
import pyarrow as pa, pyarrow.parquet as pq

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s): return s.translate(COMP)[::-1]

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

ap = argparse.ArgumentParser()
ap.add_argument("--genomes", required=True); ap.add_argument("--name", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("--introns", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/gene_introns.parquet")
ap.add_argument("--dna", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input/dna")
ap.add_argument("--max-per-genome", type=int, default=20000)
ap.add_argument("--threads", type=int, default=4); ap.add_argument("--mem", default="9GB")
ap.add_argument("--tmp", default=os.environ.get("SCRATCH", "/tmp"))
a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
G = {r["LOCUSTAG"]: r["out"] for r in csv.DictReader(open(a.genomes), delimiter="\t")}
con = duckdb.connect(); con.execute(f"set threads={a.threads}; set memory_limit='{a.mem}'; set temp_directory='{a.tmp}'")
con.execute("create temp table gl(g varchar)"); con.executemany("insert into gl values (?)", [(g,) for g in G])
sub = os.path.join(a.tmp, f"sub_{a.name}.parquet")
if not os.path.exists(sub):
    con.execute(f"""copy (select * from (select split_part(transcript_id,'_',1) g, intron_id, transcript_id, intron_number, chrom, start, "end",
      strand, splice_5, splice_3, GC_content, codon_frame,
      row_number() over (partition by split_part(transcript_id,'_',1) order by hash(intron_id)) rn
      from read_parquet('{a.introns}') where split_part(transcript_id,'_',1) in (select g from gl)) where rn <= {a.max_per_genome})
      to '{sub}' (format parquet, compression zstd)""")
schema = pa.schema([("intron_id", pa.string()), ("genome", pa.string()), ("transcript_id", pa.string()),
    ("seq", pa.string()), ("splice_5", pa.string()), ("splice_3", pa.string()), ("strand", pa.int8()),
    ("len", pa.int32()), ("intron_number", pa.int32()), ("codon_frame", pa.int8()), ("GC_content", pa.float32())])
w = pq.ParquetWriter(os.path.join(a.outdir, f"introns_{a.name}.parquet"), schema, compression="zstd")
gate = open(os.path.join(a.outdir, f"gate_{a.name}.tsv"), "w")
gate.write("LOCUSTAG\tout\tn\tmatch5\tmatch3\tboth\tboth_shift_minus1\tboth_shift_plus1\tmissing_chrom\tstatus\n")
for g, out in G.items():
    p = os.path.join(a.dna, f"{out}.scaffolds.fa.gz")
    rows = con.execute(f"select intron_id, transcript_id, intron_number, chrom, start, \"end\", strand, splice_5, splice_3, GC_content, codon_frame from read_parquet('{sub}') where g=?", [g]).fetchall()
    if not os.path.exists(p) or not rows:
        gate.write(f"{g}\t{out}\t{len(rows)}\t0\t0\t0\t0\t0\t0\tno_scaffold_or_rows\n"); continue
    seqs = read_fasta(p)
    n = m5 = m3 = both = bm = bp = miss = 0; cols = {k: [] for k in schema.names}
    for iid, tid, inum, chrom, s, e, strand, s5, s3, gc, fr in rows:
        n += 1; sc = seqs.get(chrom)
        if sc is None: miss += 1; continue
        def cut(a0, b0):
            x = sc[a0:b0]; return rc(x) if strand == -1 else x
        x = cut(s - 1, e)
        ok5 = x[:2] == s5; ok3 = x[-2:] == s3
        m5 += ok5; m3 += ok3; both += ok5 and ok3
        y = cut(s - 2, e - 1); bm += (y[:2] == s5 and y[-2:] == s3)
        z = cut(s, e + 1); bp += (z[:2] == s5 and z[-2:] == s3)
        for k, v in (("intron_id", iid), ("genome", g), ("transcript_id", tid), ("seq", x), ("splice_5", s5), ("splice_3", s3),
                     ("strand", strand), ("len", e - s + 1), ("intron_number", inum), ("codon_frame", fr), ("GC_content", gc)):
            cols[k].append(v)
    if cols["intron_id"]:
        w.write_table(pa.table(cols, schema=schema))
    frac = both / n if n else 0
    gate.write(f"{g}\t{out}\t{n}\t{m5}\t{m3}\t{both}\t{bm}\t{bp}\t{miss}\t{'ok' if frac >= 0.99 else 'check'}\n"); gate.flush()
w.close(); gate.close()
print("done", a.name)
