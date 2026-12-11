#!/usr/bin/env python3
"""Intron placement and phase for Tier A genomes, computed from gene_CDS (not from the stored codon_frame).
Check: the stored codon_frame is compared with the recomputed phase (phase after CDS i = cumulative CDS length mod 3).
Per genome: phase 0/1/2 fractions, relative position (cumulative CDS length before the intron / total CDS length),
fraction of introns in the first 20% of the CDS, median relative position of the only intron in single-intron genes,
median distance (nt) from CDS start to the first intron.
Run with /usr/bin/python3.12 from the repo root."""
import duckdb, pandas as pd, numpy as np
R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables"; OUT = "docs/intron_survey/2026-12-11/splicing"
A = pd.read_csv("docs/intron_survey/2026-12-08/tier_A.tsv", sep="\t")
c = duckdb.connect(); c.execute("set threads=2; set memory_limit='6GB'")
gs = list(A.LOCUSTAG); parts = []; n_chk = 0; n_eq = 0
c.execute("set memory_limit='3GB'")
for i in range(0, len(gs), 30):
    c.execute("drop table if exists gl"); c.execute("create temp table gl(g varchar)"); c.executemany("insert into gl values (?)", [(x,) for x in gs[i:i+30]])
    for t in ("cds", "iv", "chk"): c.execute(f"drop table if exists {t}")
    c.execute(f"""create temp table cds as select transcript_id, "order" o, "end"-start+1 len from read_parquet('{R}/gene_CDS.parquet')
       where split_part(transcript_id,'_',1) in (select g from gl)""")
    c.execute("""create temp table iv as select transcript_id, o intron_idx, cum, tot, cum % 3 phase, cum*1.0/tot rel, n_cds-1 n_introns from (
       select transcript_id, o, len, sum(len) over (partition by transcript_id order by o rows between unbounded preceding and current row) cum,
       sum(len) over (partition by transcript_id) tot, count(*) over (partition by transcript_id) n_cds, max(o) over (partition by transcript_id) mx from cds) where o < mx""")
    c.execute(f"""create temp table chk as select iv.phase, gi.codon_frame from iv join read_parquet('{R}/gene_introns.parquet') gi
       on gi.transcript_id=iv.transcript_id and gi.intron_number=iv.intron_idx where split_part(gi.transcript_id,'_',1) in (select g from gl)""")
    r = c.execute("select count(*), sum((phase=codon_frame)::int) from chk").fetchall()[0]; n_chk += r[0]; n_eq += r[1] or 0
    parts.append(c.execute("""select split_part(transcript_id,'_',1) genome, count(*) n,
       avg((phase=0)::int) ph0, avg((phase=1)::int) ph1, avg((phase=2)::int) ph2, avg(rel) mean_rel, avg((rel<=0.2)::int) frac_first20,
       median(rel) filter (n_introns=1) median_rel_single, count(*) filter (n_introns=1) n_single,
       median(cum) filter (intron_idx=0) median_first_intron_nt from iv group by 1""").df())
    print("chunk", i, flush=True)
g = pd.concat(parts)
agree = (n_chk, n_eq / n_chk)
print("stored codon_frame vs recomputed phase: n", agree[0], "fraction equal", agree[1])
g = g.merge(A[["LOCUSTAG", "PHYLUM", "CLASS", "training_class"]], left_on="genome", right_on="LOCUSTAG")
g.to_csv(f"{OUT}/placement_by_genome.tsv", sep="\t", index=False)
P = g.groupby("PHYLUM").agg(genomes=("genome", "size"), ph0=("ph0", "median"), ph1=("ph1", "median"), ph2=("ph2", "median"), frac_first20=("frac_first20", "median"),
   median_rel_single=("median_rel_single", "median"), median_first_intron_nt=("median_first_intron_nt", "median")).sort_values("genomes", ascending=False)
P.round(3).to_csv(f"{OUT}/placement_by_phylum.tsv", sep="\t")
print(P.round(3).to_string())
open(f"{OUT}/placement_check.txt", "w").write(f"stored codon_frame vs recomputed phase: introns {agree[0]}, fraction equal {agree[1]:.6f}\n")
