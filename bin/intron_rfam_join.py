#!/usr/bin/env python3
"""Join introns to genome-wide Infernal/Rfam hits, to label introns that hold a non-coding RNA.

WHY A JOIN AND NOT A NEW cmscan RUN
  infernal_rfam.parquet already holds cmscan hits for the whole genome, with contig coordinates.
  gene_introns.parquet holds intron contig coordinates. An interval join labels every intron of a
  covered genome for the cost of a query. The 2026-12-11 pilot instead scanned 500 sampled introns
  per genome (219,472 introns, 468 genomes); this join covers all introns of 4,590 genomes.

THE GENOME KEY (fixed upstream 2026-12-24)
  infernal_rfam now carries species_prefix = LOCUSTAG, like every other genome-level BFD table,
  so this joins directly and rebuilds no mapping.

  Until Fungi_BFD #150 it keyed genomes by genome_out, the genome_annotation <out> name
  ('Schizosaccharomyces_japonicus_CBS5679'), with no stored mapping. This script reconstructed it
  from samples.csv as sanitise(SPECIES + '_' + STRAIN). That reconstruction could only ever be
  partial: it required STRAIN to be non-null, so it dropped 155 of the 4,745 scanned genomes.
  RUN_INFERNAL now names its output by LOCUSTAG and the merge reads the key off the file name, so
  the reconstruction, its ambiguity check and its coverage print are all gone.

CLAN COMPETITION
  infernal_rfam keeps clan-competition losers. Counting them inflates a locus into several hits.
  Default is winners only (olp in '*','^'), the v_infernal_hits rule. --all-olp keeps every row.

CONTAINMENT
  An overlap is not the same as an intronic RNA. A ribosomal-RNA model that spans a whole gene model
  overlaps its introns but is a gene-model error, not an intron that holds an RNA. The output reports
  overlap and containment (hit inside the intron) apart, and the fraction of the intron covered.

  intron_rfam_join.py --tables DIR --samples samples.csv --prefixes F0,F1 --out part.tsv
  intron_rfam_join.py --combine 'parts/*.tsv' --out by_genome.tsv [--families fam.tsv]
Needs duckdb. Run in a SLURM job."""
import argparse, glob, os, duckdb

p = argparse.ArgumentParser()
p.add_argument("--tables"); p.add_argument("--prefixes")
# --samples is now optional, and only cross-checks that every scanned genome is still
# in samples.csv. The join itself no longer needs it.
p.add_argument("--samples")
p.add_argument("--combine"); p.add_argument("--out", required=True); p.add_argument("--families")
p.add_argument("--all-olp", action="store_true")
a = p.parse_args()
c = duckdb.connect()
c.execute(f"set threads={os.environ.get('SLURM_CPUS_PER_TASK', 4)}; set preserve_insertion_order=false")
if os.environ.get("SCRATCH"):
    c.execute(f"set temp_directory='{os.environ['SCRATCH']}'")

if a.combine:
    files = sorted(glob.glob(a.combine))
    assert files, f"no files match {a.combine}"
    c.execute(f"create table t as select * from read_csv({files!r}, delim='\t', header=true, union_by_name=true)")
    assert c.execute("select count(*)=count(distinct genome) from t").fetchone()[0], "a genome is in two parts"
    c.execute(f"copy (select * from t order by genome) to '{a.out}' (header, delimiter '\t')")
    d = c.execute("select count(*) genomes, sum(columns(* exclude (genome, locustag))) from t")
    for k, v in zip([x[0] for x in d.description], d.fetchone()):
        print(k, int(v or 0), sep="\t")
    raise SystemExit

# --- which genomes have a scan at all -------------------------------------
# species_prefix IS the LOCUSTAG, so this is the whole mapping step now.
c.execute(f"""create table cov as
  select distinct species_prefix as LOCUSTAG from read_parquet('{a.tables}/infernal_rfam.parquet')""")
tot = c.execute("select count(*) from cov").fetchone()[0]
print(f"rfam genomes {tot} (keyed by species_prefix = LOCUSTAG)", flush=True)
# A scanned genome missing from samples.csv means the store and samples.csv disagree. Say so
# instead of dropping it quietly -- the failure the old <out> reconstruction used to hide.
if a.samples:
    orphan = c.execute(f"""select count(*) from cov where LOCUSTAG not in
      (select LOCUSTAG from read_csv('{a.samples}', header=true, all_varchar=true)
       where LOCUSTAG is not null)""").fetchone()[0]
    if orphan:
        print(f"WARNING: {orphan} scanned genomes are not in samples.csv", flush=True)

olp = "" if a.all_olp else "and olp in ('*','^')"
first = True
for pre in a.prefixes.split(","):
    w = f"transcript_id >= '{pre}' and transcript_id < '{pre}~'"
    c.execute(f"""create or replace temp table r as
      select h.species_prefix tag, h.contig, least(h.seq_from, h.seq_to) s, greatest(h.seq_from, h.seq_to) e, h.target_name
      from read_parquet('{a.tables}/infernal_rfam.parquet') h
      where h.species_prefix >= '{pre}' and h.species_prefix < '{pre}~' {olp}""")
    c.execute(f"""create or replace temp table i as select intron_id, split_part(transcript_id,'_',1) tag, chrom,
      start, "end", "end"-start+1 len from read_parquet('{a.tables}/gene_introns.parquet') where {w}""")
    # one row per intron x hit; an intron can meet several models
    c.execute("""create or replace temp table ov as select i.tag, i.intron_id, i.len, r.target_name,
        (r.s >= i.start and r.e <= i."end") contained,
        (least(r.e, i."end") - greatest(r.s, i.start) + 1) * 1.0 / i.len frac
      from i join r on r.tag = i.tag and r.contig = i.chrom and r.s <= i."end" and r.e >= i.start""")
    # covered = the genome has an Infernal scan at all. Introns of an unscanned genome must not
    # dilute the rate, so the flag is carried per genome.
    q = """select i.tag genome, any_value(i.tag) locustag,
        (any_value(i.tag) in (select LOCUSTAG from cov))::int rfam_covered, count(*) introns,
        count(distinct ov.intron_id) introns_with_hit,
        count(distinct ov.intron_id) filter (ov.contained) introns_containing_hit,
        count(distinct ov.intron_id) filter (ov.frac >= 0.9) introns_90pct_covered,
        count(ov.intron_id) hit_pairs
      from i left join ov on ov.intron_id = i.intron_id group by 1"""
    c.execute(("create table res as " if first else "insert into res ") + q)
    if a.families:
        f = """select target_name, count(*) hits, count(distinct intron_id) introns, count(distinct tag) genomes,
               median(frac) median_frac, count(*) filter (contained) contained from ov group by 1"""
        c.execute(("create table fam as " if first else "insert into fam ") + f)
    first = False
    print("done", pre, flush=True)

c.execute(f"copy res to '{a.out}' (header, delimiter '\t')")
print(c.execute("""select rfam_covered, count(*) genomes, sum(introns) introns, sum(introns_with_hit) with_hit,
  sum(introns_containing_hit) containing from res group by 1 order by 1""").fetchall())
if a.families:
    c.execute(f"""copy (select target_name, sum(hits) hits, sum(introns) introns, sum(genomes) genomes,
      median(median_frac) median_frac, sum(contained) contained from fam group by 1 order by 2 desc)
      to '{a.families}' (header, delimiter '\t')""")
