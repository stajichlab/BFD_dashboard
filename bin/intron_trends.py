#!/usr/bin/env python3
"""Intron trends across BFD (genome level) and correlates of intron length. Run with /usr/bin/python3.12 from the repo root.
Inputs : docs/intron_survey/2026-12-08/summary/*.parquet, tables species/asm_stats, exclusion list, training_source_by_genome.tsv.
FIXED BEFORE ANY RESULT WAS VIEWED (2026-12-11):
  * Genome inclusion: not in exclude_genomes.tsv, in species with a CLASS, n_introns >= 1000.
  * Unit for correlations = genus (median over its genomes), so that one densely sampled genus does not dominate.
  * Notable effect: |Spearman rho| >= 0.30 with a 95% genus-bootstrap interval that excludes 0.
    A smaller |rho| is reported as weak. P-values are not used (n is large).
  * Within-genus test: genera with >= 3 genomes; values centred on the genus median; Spearman rho of centred values.
  * Each correlation is run on all genomes and on PASA-trained genomes only (annotation-class check).
  * Correlations are descriptive. They have no phylogenetic control (the tree choice is open). Genera are not independent."""
import csv, os, random, sys
import duckdb, numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/tables"
S = "docs/intron_survey/2026-12-08/summary"; OUT = "docs/intron_survey/2026-12-11/trends"
os.makedirs(OUT, exist_ok=True)
c = duckdb.connect()
excl = {r["LOCUSTAG"] for r in csv.DictReader(open("docs/coverage/2026-12-06/exclude_genomes.tsv"), delimiter="\t")}
ts = pd.read_csv("docs/training_source/2026-12-07/training_source_by_genome.tsv", sep="\t", usecols=["LOCUSTAG", "training_class"])
gp = c.execute(f"select genome, sum(n) filter (splice_5='GC' and splice_3='AG')*1.0/sum(n) frac_gcag from read_parquet('{S}/genome_splice_pairs.parquet') group by 1").df()
h = c.execute(f"""select genome, sum(n) filter (bin<=5)*1.0/sum(n) frac_lt64, sum(n) filter (bin>=9)*1.0/sum(n) frac_ge512 from read_parquet('{S}/genome_len_hist.parquet') group by 1""").df()
d = c.execute(f"""select s.genome, n_introns, n_transcripts, len_q05, len_median, len_q95, frac_3n, frac_gtag, gc_mean,
   n_introns*1.0/n_transcripts introns_per_tx, sp.PHYLUM phylum, sp."CLASS" as "class", sp."ORDER" as ord, sp.GENUS genus,
   a.total_length_bp, a.gc_pct genome_gc
  from read_parquet('{S}/genome_intron_summary.parquet') s join read_parquet('{R}/species.parquet') sp on sp.LOCUSTAG=s.genome
  left join read_parquet('{R}/asm_stats.parquet') a on a.ASMID=sp.ASMID where n_introns>=1000""").df()
d = d[~d.genome.isin(excl) & d["class"].notna() & d.genus.notna()].merge(gp, on="genome", how="left").merge(h, on="genome", how="left").merge(ts, left_on="genome", right_on="LOCUSTAG", how="left")
d["log2_len"] = np.log2(d.len_median); d["log10_genome"] = np.log10(d.total_length_bp); d["frac_gcag"] = d.frac_gcag.fillna(0)
d.to_csv(f"{OUT}/genome_table.tsv.gz", sep="\t", index=False)
lines = []
def w(x=""): lines.append(x); print(x)
w("# Intron trends across BFD (2026-12-11)\n")
w(f"Script `bin/intron_trends.py`. Genomes: {len(d)} (after exclusion list, n_introns >= 1000), {d.genus.nunique()} genera, {d['class'].nunique()} classes, {d.phylum.nunique()} phyla.")
w(f"Annotation class: " + ", ".join(f"{k} {v}" for k, v in d.training_class.fillna('unknown').value_counts().items()) + ".\n")
w("The decision rules are in the script header and were fixed before the results were viewed. Correlations are descriptive: no phylogenetic control, genera are not independent.\n")
# per class table
g = d.groupby("class").agg(genomes=("genome", "size"), genera=("genus", "nunique"), len_median=("len_median", "median"), len_q05=("len_q05", "median"), len_q95=("len_q95", "median"),
    frac_3n=("frac_3n", "median"), frac_gcag=("frac_gcag", "median"), introns_per_tx=("introns_per_tx", "median"), gc_mean=("gc_mean", "median"), frac_lt64=("frac_lt64", "median")).query("genomes>=10").sort_values("genomes", ascending=False)
g.round(3).to_csv(f"{OUT}/by_class.tsv", sep="\t")
w("## Per class (classes with >= 10 genomes; medians over genomes)\n")
w("| class | genomes | genera | median intron len | q05 | q95 | frac 3n | frac GC-AG | introns/transcript | intron GC % | frac < 64 nt |\n|---|---|---|---|---|---|---|---|---|---|---|")
for k, r in g.iterrows():
    w(f"| {k} | {r.genomes:.0f} | {r.genera:.0f} | {r.len_median:.0f} | {r.len_q05:.0f} | {r.len_q95:.0f} | {r.frac_3n:.3f} | {r.frac_gcag:.4f} | {r.introns_per_tx:.2f} | {r.gc_mean:.1f} | {r.frac_lt64:.3f} |")
# correlations
rng = np.random.default_rng(1)
PAIRS = [("log2_len", "log10_genome"), ("log2_len", "genome_gc"), ("log2_len", "gc_mean"), ("log2_len", "introns_per_tx"), ("introns_per_tx", "log10_genome"), ("gc_mean", "genome_gc"), ("frac_3n", "log2_len"), ("frac_gcag", "log2_len"), ("frac_lt64", "log10_genome")]
def corr(df, x, y, boot=500):
    gm = df.groupby("genus")[[x, y]].median().dropna()
    if len(gm) < 20: return None
    rho = spearmanr(gm[x], gm[y])[0]; b = []
    for _ in range(boot):
        s = gm.iloc[rng.integers(0, len(gm), len(gm))]; b.append(spearmanr(s[x], s[y])[0])
    return rho, np.percentile(b, 2.5), np.percentile(b, 97.5), len(gm)
def within(df, x, y):
    k = df.groupby("genus").filter(lambda t: len(t) >= 3)
    if k.genus.nunique() < 20: return None
    cx = k[x] - k.groupby("genus")[x].transform("median"); cy = k[y] - k.groupby("genus")[y].transform("median")
    m = cx.notna() & cy.notna(); return spearmanr(cx[m], cy[m])[0], k.genus.nunique()
rows = []
for name, sub in (("all", d), ("PASA", d[d.training_class == "PASA"])):
    for x, y in PAIRS:
        r = corr(sub, x, y); wi = within(sub, x, y)
        if r: rows.append(dict(set=name, x=x, y=y, genera=r[3], rho=r[0], lo=r[1], hi=r[2], notable=bool(abs(r[0]) >= 0.3 and (r[1] > 0 or r[2] < 0)), within_genus_rho=wi[0] if wi else None, within_genera=wi[1] if wi else None))
cr = pd.DataFrame(rows); cr.round(3).to_csv(f"{OUT}/correlations.tsv", sep="\t", index=False)
w("\n## Correlations (Spearman rho on genus medians; 95% genus-bootstrap interval; within-genus rho on centred values)\n")
w("| set | x | y | genera | rho | 95% interval | notable (|rho|>=0.3, interval excludes 0) | within-genus rho (genera) |\n|---|---|---|---|---|---|---|---|")
for _, r in cr.iterrows():
    w(f"| {r.set} | {r.x} | {r.y} | {r.genera} | {r.rho:.3f} | [{r.lo:.3f}, {r.hi:.3f}] | {'yes' if r.notable else 'no'} | " + (f"{r.within_genus_rho:.3f} ({r.within_genera})" if pd.notna(r.within_genus_rho) else "n/a") + " |")
# figures
gm = d.groupby("genus").agg(log2_len=("log2_len", "median"), log10_genome=("log10_genome", "median"), phylum=("phylum", "first"), introns_per_tx=("introns_per_tx", "median")).dropna()
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for p, t in gm.groupby("phylum"):
    if len(t) >= 15: ax[0].scatter(t.log10_genome, t.log2_len, s=8, alpha=.6, label=p); ax[1].scatter(t.introns_per_tx, t.log2_len, s=8, alpha=.6)
ax[0].set_xlabel("log10 assembly size (bp), genus median"); ax[0].set_ylabel("log2 median intron length"); ax[0].legend(fontsize=7, markerscale=2)
ax[1].set_xlabel("introns per transcript, genus median"); ax[1].set_ylabel("log2 median intron length")
plt.tight_layout(); plt.savefig(f"{OUT}/fig_length_vs_genome.png", dpi=130); plt.close()
top = list(g.index[:14]); fig, ax = plt.subplots(figsize=(9, 4.5))
ax.boxplot([d[d["class"] == k].log2_len for k in top], tick_labels=top, showfliers=False); ax.set_ylabel("log2 median intron length (genomes)"); plt.xticks(rotation=60, ha="right", fontsize=8)
plt.tight_layout(); plt.savefig(f"{OUT}/fig_length_by_class.png", dpi=130); plt.close()
open(f"{OUT}/trends_report.md", "w").write("\n".join(lines) + "\n")
