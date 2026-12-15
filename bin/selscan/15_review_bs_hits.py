#!/usr/bin/env python3
"""Phase 2 hit review: flag branch-site hits whose BEB sites look like a divergent or gapped segment (the Drk1 C-8d pattern).
Rule (chosen after seeing the hit list; not pre-registered):
  clustered : >= 4 BEB sites inside any 10-codon window, or >= 3 contiguous sites;
  gap_sites : >= 30% of BEB sites have '-' as the reference residue (the first sequence has a gap there);
  divergent (COCC1 only, single foreground sequence): in the +-5 codon windows around the BEB sites the foreground sequence has a mean column identity (fraction of the other sequences with the same amino acid) < 0.30, or >= 30% gap/masked codons, and lower than the same measure over the whole gene.
suspect = clustered or gap_sites or divergent.  Input: branchsite_hits.tsv, trimmed alignments.  Output: branchsite_hits_reviewed.tsv
"""
import argparse, csv, os
import pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--hits", required=True); ap.add_argument("--src", required=True); ap.add_argument("--taxa", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
g2l = {r["GENUS"]: r["LOCUSTAG"] for r in csv.DictReader(open(a.taxa), delimiter="\t")}
h = pd.read_csv(a.hits, sep="\t"); rows = []
CODON = dict(zip([x + y + z for x in "TCAG" for y in "TCAG" for z in "TCAG"], "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
def col_id(seqs, i, cols):
    """mean over the columns where sequence i has a residue: fraction of the other sequences (with a residue there) that carry the same amino acid"""
    v = []
    for j in cols:
        if seqs[i][j] == "---": continue
        ai = CODON.get(seqs[i][j], "X"); ok = [CODON.get(s[j], "X") for k, s in enumerate(seqs) if k != i and s[j] != "---"]
        if ok: v.append(sum(1 for x in ok if x == ai) / len(ok))
    return sum(v) / len(v) if v else float("nan")
for _, r in h.iterrows():
    sites = [(int("".join(c for c in x.split(":")[0] if c.isdigit())), x.split(":")[0][-1]) for x in str(r.BEB_fg_sites).split(";") if x and x != "nan"]
    pos = sorted(p for p, _ in sites); n = len(pos)
    clus = any(sum(1 for q in pos if p <= q < p + 10) >= 4 for p in pos) or any(pos[i + 2] - pos[i] == 2 for i in range(n - 2))
    gap = n > 0 and sum(1 for _, c in sites if c == "-") / n >= 0.30
    div = ""; gw = ""; loc = ""; gapf = ""
    if r.fg == "COCC1" and n:
        L = open(f"{a.src}/aln/{r.OG}.codon.phy").read().split("\n")[1:]
        nm = {l.split("\t")[0]: l.split("\t")[1].split("|")[0] for l in open(f"{a.src}/aln/{r.OG}.names")}
        keys = [x.split(None, 1)[0] for x in L if x.strip()]; seqs = [x.split(None, 1)[1].strip() for x in L if x.strip()]
        seqs = [[s[3 * j:3 * j + 3] for j in range(len(s) // 3)] for s in seqs]
        fi = [i for i, k in enumerate(keys) if nm[k] == g2l["Coccidioides"]]
        if fi:
            i = fi[0]; nc = len(seqs[i]); win = sorted({j for p in pos for j in range(max(0, p - 6), min(nc, p + 5))})
            loc = col_id(seqs, i, win); gw = col_id(seqs, i, range(nc)); gapf = sum(1 for j in win if seqs[i][j] == "---") / len(win)
            div = (loc < 0.30 and loc < gw) or gapf >= 0.30
    sus = bool(clus or gap or div)
    rows.append(dict(OG=r.OG, fg=r.fg, q=r.q, LRT=r.LRT, w2_fg=r.w2_fg, n_sites=n, clustered=clus, gap_sites=gap, local_id=loc, genewide_id=gw, local_gap_frac=gapf, divergent=div, suspect=sus, sp_name=r.get("sp_name")))
o = pd.DataFrame(rows); o.to_csv(a.out, sep="\t", index=False)
print(o.groupby("fg").agg(hits=("OG", "size"), suspect=("suspect", "sum"), clustered=("clustered", "sum"), gap_sites=("gap_sites", "sum")).to_string())
print(o[~o.suspect][["OG", "fg", "q", "w2_fg", "n_sites", "sp_name"]].to_string())
