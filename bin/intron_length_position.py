#!/usr/bin/env python3
"""Intron length by position in the gene (Tier A). Run with /usr/bin/python3.12 from the repo root.
Per genome: median log2 length of introns by intron number (first, second, third, fourth or later) and the median length of introns by
relative CDS position tertile is not computed. Test: per genome, log2 median length of first introns minus log2 median length of later introns
(intron number >= 1), among genomes with >= 200 first introns and >= 200 later introns. Report by phylum: median difference over genomes and the
fraction of genomes with a positive difference.
FIXED BEFORE RESULTS: a phylum is described only if it has >= 10 genomes; a difference of 0.15 in log2 length (about 11%) is the effect-size margin,
the same as in bin/tier_compare.py."""
import duckdb, pandas as pd, numpy as np
R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables"; OUT = "docs/intron_survey/2026-12-11/splicing"
A = pd.read_csv("docs/intron_survey/2026-12-08/tier_A.tsv", sep="\t"); gs = list(A.LOCUSTAG)
c = duckdb.connect(); c.execute("set threads=2; set memory_limit='3GB'"); parts = []
for i in range(0, len(gs), 40):
    c.execute("drop table if exists gl"); c.execute("create temp table gl(g varchar)"); c.executemany("insert into gl values (?)", [(x,) for x in gs[i:i+40]])
    parts.append(c.execute(f"""select split_part(transcript_id,'_',1) genome, least(intron_number,3) pos, count(*) n, median(log2("end"-start+1)) med_log2
       from read_parquet('{R}/gene_introns.parquet') where split_part(transcript_id,'_',1) in (select g from gl) group by 1,2""").df())
    print("chunk", i, flush=True)
d = pd.concat(parts); d.to_csv(f"{OUT}/length_by_intron_number.tsv", sep="\t", index=False)
w = d.pivot(index="genome", columns="pos", values=["n", "med_log2"]); w.columns = [f"{a}_{b}" for a, b in w.columns]
w["later_n"] = w[["n_1", "n_2", "n_3"]].sum(axis=1)
# later-intron median approximated by the n-weighted mean of the three later-position medians
w["later_med"] = sum(w[f"n_{k}"].fillna(0) * w[f"med_log2_{k}"].fillna(0) for k in (1, 2, 3)) / w.later_n
w["diff"] = w.med_log2_0 - w.later_med
ok = w[(w.n_0 >= 200) & (w.later_n >= 200)].join(A.set_index("LOCUSTAG")[["PHYLUM"]])
S = ok.groupby("PHYLUM").agg(genomes=("diff", "size"), median_diff_log2=("diff", "median"), frac_positive=("diff", lambda x: (x > 0).mean())).query("genomes>=10").sort_values("genomes", ascending=False)
S.round(3).to_csv(f"{OUT}/first_vs_later_length.tsv", sep="\t"); print(S.round(3).to_string())
print("all genomes", len(ok), "median diff", round(ok["diff"].median(), 3), "frac positive", round((ok["diff"] > 0).mean(), 3))
