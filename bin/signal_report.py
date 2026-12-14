#!/usr/bin/env python3
"""Summarise Tier A signal matrices per phylum: 5'ss and 3'ss consensus information, branch-point candidates.
Inputs: signal_A_{pwm,bp,bp_dist}.parquet, tier_A.tsv. Output: docs/intron_survey/<date>/signal_report.md
Information content per position = 2 - H(base freq) in bits, summed per phylum over genomes (counts pooled).
Run with /usr/bin/python3.12 from the repo root."""
import csv, math, sys
import duckdb
D = sys.argv[1]; A = sys.argv[2]
con = duckdb.connect()
con.execute("create table a(g varchar, phylum varchar)")
con.executemany("insert into a values (?,?)", [(r["LOCUSTAG"], r["PHYLUM"]) for r in csv.DictReader(open(f"{D}/tier_A.tsv"), delimiter="\t")])
out = open(f"{D}/signal_report.md", "w")
def w(x=""): out.write(x + "\n"); print(x)
w("# Splice-site and branch-point candidates, Tier A (2026-12-08)\n")
w("At most 5,000 introns per genome (first 5,000 in file order, which is a hash order). 5'ss positions are intron positions 1-12 (GT = 1-2). 3'ss positions are the last 30 nt.\n")
def ic(rows):
    tot = sum(n for _, n in rows)
    if tot == 0: return 0.0
    return 2 + sum((n / tot) * math.log2(n / tot) for _, n in rows if n)
for reg, lab, rngs in (("5ss", "5' splice site: information (bits) at positions 3-8 (after GT)", range(2, 8)), ("3ss", "3' splice site: information (bits) at positions 20-25 of the last 30 nt (columns give the offset from the final nucleotide, which is 0; AG is -1,0)", range(20, 26))):
    w(f"## {lab}\n")
    w("| phylum | genomes | " + " | ".join(str(p + 1 if reg == '5ss' else p - 29) for p in rngs) + " | top base per position |\n|---|---|" + "---|" * (len(list(rngs)) + 1))
    for ph, in con.execute("select phylum from a group by 1 order by count(*) desc").fetchall():
        ng = con.execute("select count(distinct genome) from read_parquet(?) p join a on a.g=p.genome where phylum=? and region=?", [f"{A}/signal_A_pwm.parquet", ph, reg]).fetchone()[0]
        if not ng: continue
        cells = []; tops = []
        for pos in rngs:
            rows = con.execute("select base, sum(n) from read_parquet(?) p join a on a.g=p.genome where phylum=? and region=? and pos=? group by 1", [f"{A}/signal_A_pwm.parquet", ph, reg, pos]).fetchall()
            cells.append(f"{ic(rows):.2f}"); tops.append(max(rows, key=lambda r: r[1])[0] if rows else "-")
        w(f"| {ph} | {ng} | " + " | ".join(cells) + f" | {''.join(tops)} |")
w("\n## Branch-point candidates (best 7-mer within 2 mismatches of TACTAAC in the window -60..-8; introns >= 60 nt)\n")
w("The motif is the S. cerevisiae consensus. Fungal branch points differ, so a low hit rate does not show that a lineage lacks branch points.\n")
w("**Not interpretable yet without a null.** A random 7-mer is within 2 mismatches of TACTAAC with probability (1 + 21 + 189) / 16,384 = 1.3% per position. Over a 46-position window about 45% of random introns would have a candidate. The counts below therefore include many chance hits. The next step is the same search on reverse-complemented introns and on windows from the 5' half of the same introns, and a comparison of the modal distance and 7-mer enrichment against those controls.\n")
w("| phylum | introns with a candidate | most common 7-mer (share) | modal distance from 3' end (nt) |\n|---|---|---|---|")
for ph, in con.execute("select phylum from a group by 1 order by count(*) desc").fetchall():
    t = con.execute("select kmer, sum(n) from read_parquet(?) p join a on a.g=p.genome where phylum=? group by 1 order by 2 desc", [f"{A}/signal_A_bp.parquet", ph]).fetchall()
    if not t: continue
    tot = sum(n for _, n in t)
    d = con.execute("select dist, sum(n) from read_parquet(?) p join a on a.g=p.genome where phylum=? group by 1 order by 2 desc limit 1", [f"{A}/signal_A_bp_dist.parquet", ph]).fetchone()
    w(f"| {ph} | {int(tot)} | {t[0][0]} ({t[0][1]/tot:.1%}) | {d[0]} |")
out.close()
