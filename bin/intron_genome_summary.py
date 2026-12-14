#!/usr/bin/env python3
"""Per-genome intron summaries from gene_introns.parquet (Phase 1, tree-free parts).
Genome key = split_part(transcript_id,'_',1) (the LOCUSTAG). Excludes docs exclusion list if given.
Outputs (parquet) in --outdir:
  genome_intron_summary  one row per genome: n_introns, n_transcripts, length quantiles, mean, 3n fraction,
                         len mod 3 counts, canonical GT-AG fraction, mean GC, phase counts
  genome_len_hist        genome, log2 length bin (floor(log2(len))), n
  genome_splice_pairs    genome, splice_5, splice_3, n
Intron length = end - start + 1. Run with /usr/bin/python3.12.
"""
import argparse, csv, os
import duckdb

ap = argparse.ArgumentParser()
ap.add_argument("--introns", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables/gene_introns.parquet")
ap.add_argument("--outdir", required=True)
ap.add_argument("--exclude", default="")
ap.add_argument("--threads", type=int, default=4)
ap.add_argument("--mem", default="24GB")
ap.add_argument("--tmp", default=os.environ.get("SCRATCH", "/tmp"))
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
con = duckdb.connect()
con.execute(f"set threads={a.threads}; set memory_limit='{a.mem}'; set temp_directory='{a.tmp}'")
if a.exclude:
    ex = [r["LOCUSTAG"] for r in csv.DictReader(open(a.exclude), delimiter="\t")]
    con.execute("create temp table ex(g varchar)")
    con.executemany("insert into ex values (?)", [(e,) for e in ex])
    filt = "where split_part(transcript_id,'_',1) not in (select g from ex)"
else:
    filt = ""
con.execute(f"""create temp view v as select split_part(transcript_id,'_',1) g, transcript_id,
  (\"end\"-start+1) len, splice_5, splice_3, GC_content, codon_frame from read_parquet('{a.introns}') {filt}""")
O = a.outdir
con.execute(f"""copy (select g genome, count(*) n_introns, count(distinct transcript_id) n_transcripts,
  approx_quantile(len,0.05) len_q05, approx_quantile(len,0.5) len_median, approx_quantile(len,0.95) len_q95,
  avg(len) len_mean, avg((len%3=0)::int) frac_3n,
  sum((len%3=0)::int) n_mod0, sum((len%3=1)::int) n_mod1, sum((len%3=2)::int) n_mod2,
  avg((splice_5='GT' and splice_3='AG')::int) frac_gtag, avg(GC_content) gc_mean,
  sum((codon_frame=0)::int) n_phase0, sum((codon_frame=1)::int) n_phase1, sum((codon_frame=2)::int) n_phase2
  from v group by g) to '{O}/genome_intron_summary.parquet' (format parquet, compression zstd)""")
con.execute(f"""copy (select g genome, floor(log2(greatest(len,1)))::int bin, count(*) n from v group by 1,2)
  to '{O}/genome_len_hist.parquet' (format parquet, compression zstd)""")
con.execute(f"""copy (select g genome, splice_5, splice_3, count(*) n from v group by 1,2,3)
  to '{O}/genome_splice_pairs.parquet' (format parquet, compression zstd)""")
print(con.execute(f"select count(*), sum(n_introns) from read_parquet('{O}/genome_intron_summary.parquet')").fetchall())
