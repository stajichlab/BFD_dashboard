#!/usr/bin/env python3
"""Check gene_introns.codon_position and codon_frame against values recomputed from gene_CDS, for every intron.

Each intron is matched to the gap between two consecutive CDS segments of its transcript by exact start and end
(not by intron_number, which can also count UTR introns).
  cum = coding bases 5' of the gap; expected codon_position = cum // 3; expected codon_frame = cum % 3.
  next = the same values one CDS segment later: the old off-by-one-exon error.
  short_by_1_or_2 = stored offset is 1 or 2 nt less than cum: the table builder skips the 1-2 bases of an
  incomplete first codon (first CDS frame > 0), which gene_CDS lengths still include. The stored value is then in frame.
Introns with no such gap (for example UTR introns) are counted apart, with the number that hold a stored value.

  intron_codon_position_check.py --tables DIR --prefixes F0,F1 --out part.tsv     one row per genome
  intron_codon_position_check.py --combine 'parts/*.tsv' --out by_genome.tsv      join the parts, print totals
Needs duckdb. Run in a SLURM job."""
import argparse, os, duckdb
p = argparse.ArgumentParser()
p.add_argument("--tables"); p.add_argument("--prefixes"); p.add_argument("--combine"); p.add_argument("--out", required=True)
a = p.parse_args()
c = duckdb.connect()
c.execute(f"set threads={os.environ.get('SLURM_CPUS_PER_TASK', 2)}; set preserve_insertion_order=false")
if os.environ.get("SCRATCH"): c.execute(f"set temp_directory='{os.environ['SCRATCH']}'")
if a.combine:
    c.execute(f"create table t as select * from read_csv('{a.combine}', delim='\t', header=true)")
    assert c.execute("select count(*)=count(distinct genome) from t").fetchone()[0], "a genome is in two parts"
    c.execute(f"copy (select * from t order by genome) to '{a.out}' (header, delimiter '\t')")
    d = c.execute("select count(*) genomes, sum(columns(* exclude genome)) from t")
    for k, v in zip([x[0] for x in d.description], d.fetchone()): print(k, int(v), sep="\t")
    raise SystemExit
for n, pre in enumerate(a.prefixes.split(",")):
    # range filter: lets duckdb skip row groups; '~' sorts after every id character
    w = f"transcript_id >= '{pre}' and transcript_id < '{pre}~'"
    c.execute(f"""create or replace temp table j as select transcript_id, least("end", ne)+1 s, greatest(start, ns)-1 e, cum, cum+nl nxt from (
        select transcript_id, start, "end", sum("end"-start+1) over (w rows unbounded preceding) cum,
          lead(start) over w ns, lead("end") over w ne, lead("end"-start+1) over w nl
        from read_parquet('{a.tables}/gene_CDS.parquet') where {w} window w as (partition by transcript_id order by "order")) where ns is not null""")
    q = f"""select split_part(i.transcript_id,'_',1) genome, count(*) introns, count(j.cum) coding,
        count(*) filter (j.cum is not null and i.codon_position = j.cum//3) position_ok,
        count(*) filter (j.cum is not null and i.codon_frame = j.cum%3) frame_ok,
        count(*) filter (j.cum is not null and i.codon_position = j.cum//3 and i.codon_frame = j.cum%3) both_ok,
        count(*) filter (j.cum is not null and (i.codon_position is null or i.codon_frame is null)) coding_null,
        count(*) filter (j.cum is not null and i.codon_position is not null and not (i.codon_position = j.cum//3 and i.codon_frame = j.cum%3)
                         and i.codon_position = j.nxt//3 and i.codon_frame = j.nxt%3) equals_next_exon,
        count(*) filter (i.codon_position*3 + i.codon_frame - j.cum in (-1,-2)) short_by_1_or_2,
        count(*) filter (j.cum is null) no_gap, count(*) filter (j.cum is null and i.codon_position is not null) no_gap_with_value
      from (select transcript_id, start, "end", codon_position, codon_frame from read_parquet('{a.tables}/gene_introns.parquet') where {w}) i
      left join j on j.transcript_id=i.transcript_id and j.s=i.start and j.e=i."end" group by 1"""
    c.execute(("create table r as " if n == 0 else "insert into r ") + q)
c.execute(f"copy r to '{a.out}' (header, delimiter '\t')")
print(a.prefixes, c.execute("select count(*), sum(introns), sum(coding), sum(both_ok) from r").fetchone())
