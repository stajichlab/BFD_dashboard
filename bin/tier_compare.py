#!/usr/bin/env python3
"""Tier A descriptives and Tier B paired comparison (PASA vs non-PASA within genus). Spec 2026-12-06 Decisions 2-5, 11.
Inputs: summary/genome_intron_summary.parquet, genome_splice_pairs.parquet, tier_A.tsv, tier_B_paired.tsv.
EFFECT-SIZE MARGINS (fixed 2026-12-08 BEFORE any PASA vs non-PASA result was viewed). Two sets "agree" for a metric when the
95% genus-level bootstrap interval of the mean paired difference (PASA minus non-PASA) lies inside +/- margin:
  frac_gtag      0.010   (fraction of introns with GT..AG)
  frac_3n        0.020   (fraction of intron lengths divisible by 3)
  log2_len_med   0.150   (log2 of median intron length; about 11% in length)
  introns_per_tx 0.300   (introns per intron-bearing transcript)
  gc_mean        1.000   (mean intron GC, percentage points)
Unit of resampling = genus. A phylum is reported only when it has >= 10 paired genera. Non-PASA is also split by class
(BUSCO, ab-initio-reuse, other). Run with /usr/bin/python3.12 from the repo root.
"""
import csv, math, os, random, sys
import duckdb
D = sys.argv[1] if len(sys.argv) > 1 else "docs/intron_survey/2026-12-08"
MARG = {"frac_gtag": 0.010, "frac_3n": 0.020, "log2_len_med": 0.150, "introns_per_tx": 0.300, "gc_mean": 1.0}
con = duckdb.connect()
con.execute(f"create view s as select genome, n_introns, n_transcripts, len_median, frac_3n, frac_gtag, gc_mean, n_introns*1.0/n_transcripts introns_per_tx, log2(len_median) log2_len_med from read_parquet('{D}/summary/genome_intron_summary.parquet')")
def tsv(p): return list(csv.DictReader(open(p), delimiter="\t"))
A = tsv(f"{D}/tier_A.tsv"); B = tsv(f"{D}/tier_B_paired.tsv")
con.execute("create table a(g varchar, phylum varchar, class varchar, tc varchar)")
con.executemany("insert into a values (?,?,?,?)", [(r["LOCUSTAG"], r["PHYLUM"], r["CLASS"], r["training_class"]) for r in A])
con.execute("create table b(g varchar, phylum varchar, genus varchar, tc varchar)")
con.executemany("insert into b values (?,?,?,?)", [(r["LOCUSTAG"], r["PHYLUM"], r["GENUS"], r["training_class"]) for r in B])
out = open(f"{D}/tier_compare_report.md", "w")
def w(x=""): out.write(x + "\n"); print(x)
w("# Tier A and Tier B comparison (2026-12-08)\n")
w("Margins fixed before viewing results: " + ", ".join(f"{k} +/-{v}" for k, v in MARG.items()) + ".\n")
w("## Tier A: per phylum (genome-level medians)\n")
w("| phylum | n | median intron len (nt) | frac 3n | frac GT-AG | introns per transcript | mean GC |\n|---|---|---|---|---|---|---|")
for r in con.execute("""select a.phylum, count(*), median(len_median), median(frac_3n), median(frac_gtag), median(introns_per_tx), median(gc_mean)
   from a join s on s.genome=a.g group by 1 order by 2 desc""").fetchall():
    w(f"| {r[0]} | {r[1]} | {r[2]:.0f} | {r[3]:.3f} | {r[4]:.3f} | {r[5]:.2f} | {r[6]:.1f} |")
w("\n## Tier A: annotation class composition by phylum\n")
w("| phylum | PASA | BUSCO | reuse | other |\n|---|---|---|---|---|")
for r in con.execute("""select phylum, sum((tc='PASA')::int), sum((tc='BUSCO')::int), sum((tc='ab-initio-reuse')::int), sum((tc not in ('PASA','BUSCO','ab-initio-reuse'))::int)
   from a group by 1 order by 2 desc""").fetchall():
    w(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]} |")
w("\n## Tier A: splice-site pair fractions per phylum (Tier A genomes, summed introns)\n")
w("| phylum | introns | GT-AG | GC-AG | AT-AC | other |\n|---|---|---|---|---|---|")
for r in con.execute(f"""select a.phylum, sum(n), coalesce(sum(n) filter (splice_5='GT' and splice_3='AG'),0)/sum(n), coalesce(sum(n) filter (splice_5='GC' and splice_3='AG'),0)/sum(n),
   coalesce(sum(n) filter (splice_5='AT' and splice_3='AC'),0)/sum(n), 1 - coalesce(sum(n) filter ((splice_5='GT' and splice_3='AG') or (splice_5='GC' and splice_3='AG') or (splice_5='AT' and splice_3='AC')),0)/sum(n)
   from read_parquet('{D}/summary/genome_splice_pairs.parquet') p join a on a.g=p.genome group by 1 order by 2 desc""").fetchall():
    w(f"| {r[0]} | {int(r[1])} | {r[2]:.4f} | {r[3]:.4f} | {r[4]:.5f} | {r[5]:.4f} |")
# Tier B paired
rows = con.execute("select b.genus, b.phylum, (b.tc='PASA') pasa, b.tc, s.* exclude (genome) from b join s on s.genome=b.g").fetchall()
cols = [d[0] for d in con.description]
ix = {c: i for i, c in enumerate(cols)}
rnd = random.Random(1)
def paired(metric, classes=None, phylum=None):
    per = {}
    for r in rows:
        if phylum and r[ix["phylum"]] != phylum: continue
        g = r[ix["genus"]]; v = r[ix[metric]]
        if v is None: continue
        p = r[ix["pasa"]]
        if not p and classes and r[ix["tc"]] not in classes: continue
        per.setdefault(g, {True: [], False: []})[p].append(v)
    d = [sum(x[True]) / len(x[True]) - sum(x[False]) / len(x[False]) for x in per.values() if x[True] and x[False]]
    if len(d) < 3: return None
    bs = sorted(sum(rnd.choice(d) for _ in d) / len(d) for _ in range(2000))
    return len(d), sum(d) / len(d), bs[50], bs[1949]
def line(label, **kw):
    cells = []
    for m, mg in MARG.items():
        r = paired(m, **kw)
        if r is None: cells.append("n<3"); continue
        n, mean, lo, hi = r; ok = "agree" if (lo >= -mg and hi <= mg) else "differ"
        cells.append(f"{mean:+.3f} [{lo:+.3f},{hi:+.3f}] {ok}")
    w(f"| {label} | {r[0] if r else ''} | " + " | ".join(cells) + " |")
w("\n## Tier B: PASA minus non-PASA, mean of within-genus differences (genus-level bootstrap 95% interval; agree = interval inside the margin)\n")
w("| set | genera | " + " | ".join(MARG) + " |\n|---|---|" + "---|" * len(MARG))
line("all phyla, non-PASA = all")
for cl in (["BUSCO"], ["ab-initio-reuse"]):
    line(f"all phyla, non-PASA = {cl[0]}", classes=set(cl))
ph = con.execute("select phylum, count(distinct genus) from b group by 1 order by 2 desc").fetchall()
for p, n in ph:
    if n >= 10: line(f"{p}", phylum=p)
w("\nPhyla with fewer than 10 paired genera are not reported: " + ", ".join(f"{p} ({n})" for p, n in ph if n < 10) + ".")
out.close()
