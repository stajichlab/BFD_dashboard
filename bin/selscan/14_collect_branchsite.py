#!/usr/bin/env python3
"""Phase 2 collection: branch-site results per foreground, BH q-values per foreground, comparison of the dimorphic foreground with the controls.
Hit rule (set before reading results): q < 0.05 (BH, per foreground, over genes with status ok) and foreground omega2 > 1.
Flags: edge = all BEB sites (P > 0.95) within 20 codons of an end of the trimmed alignment; omega2 >= 100 with p2a+p2b < 0.02 = 'extreme omega on few sites' (the Drk1 C-8d pattern).
Comparison: Fisher exact test (two-sided) of the hit rate AJE6 vs each control foreground (different clades, different depths: a rough contrast, not a matched test).
Outputs in --res: branchsite_all.tsv.gz, branchsite_summary.txt, branchsite_hits.tsv
"""
import argparse, glob, os
import numpy as np, pandas as pd
from math import comb
ap = argparse.ArgumentParser(); ap.add_argument("--dir", required=True, help="one or more analysis dirs, comma separated"); ap.add_argument("--res", required=True); ap.add_argument("--annot", default=None)
a = ap.parse_args(); os.makedirs(a.res, exist_ok=True)
fs = [f for dd in a.dir.split(",") for f in glob.glob(f"{dd}/codeml_res/[bcde]*.tsv") if os.path.getsize(f) > 0]
d = pd.concat([pd.read_csv(f, sep="\t") for f in fs]).drop_duplicates(["OG", "fg"], keep="last").reset_index(drop=True)
for c in ("LRT", "p", "p2a", "p2b", "w2_fg", "n_codons"): d[c] = pd.to_numeric(d[c], errors="coerce")
d["q"] = np.nan
for fg, g in d[d.status == "ok"].groupby("fg"):
    p = g.p.values; o = np.argsort(p); n = len(p); q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    d.loc[g.index, "q"] = np.minimum(q, 1)
def edge(r):
    s = r.BEB_fg_sites
    if not isinstance(s, str) or not s: return False
    pos = [int("".join(ch for ch in x.split(":")[0] if ch.isdigit())) for x in s.split(";")]
    return all(x <= 20 or x > r.n_codons - 20 for x in pos)
d["edge_only"] = d.apply(edge, axis=1)
d["extreme"] = (d.w2_fg >= 100) & ((d.p2a + d.p2b) < 0.02)
d["hit"] = (d.q < 0.05) & (d.w2_fg > 1)
d.to_csv(f"{a.res}/branchsite_all.tsv.gz", sep="\t", index=False)
L = [f"genes x foreground rows: {len(d)}"]
rows = []
for fg, g in d.groupby("fg"):
    ok = g[g.status == "ok"]
    rows.append((fg, len(g), len(ok), int((g.status == "too few foreground tips").sum()), int((g.status == "foreground not monophyletic in pruned tree").sum()),
                 int(g.status.isin(["timeout", "incomplete", "stage 1 failed"]).sum()), int((ok.p < 0.05).sum()), int(ok.hit.sum()),
                 int((ok.hit & ok.edge_only).sum()), int((ok.hit & ok.extreme).sum())))
S = pd.DataFrame(rows, columns=["fg", "rows", "ok", "too_few_tips", "not_monophyletic", "failed", "p<0.05", "hits(q<0.05,w2>1)", "hits_edge_only", "hits_extreme_w2"])
S["rate_p<0.05"] = (S["p<0.05"] / S.ok).round(4); S["rate_hit"] = (S["hits(q<0.05,w2>1)"] / S.ok).round(4)
L.append(S.to_string(index=False))
def fisher(a1, n1, a2, n2):
    N = n1 + n2; K = a1 + a2; den = comb(N, K); pr = lambda x: comb(n1, x) * comb(N - n1, K - x) / den
    p0 = pr(a1); return sum(pr(x) for x in range(max(0, K - n2), min(n1, K) + 1) if pr(x) <= p0 * (1 + 1e-9))
if "AJE6" in set(S.fg):
    A = S[S.fg == "AJE6"].iloc[0]
    for c in S.fg:
        if c in ("AJE6",): continue
        C = S[S.fg == c].iloc[0]
        L.append(f"Fisher AJE6 vs {c}, p<0.05 rate: {A['p<0.05']}/{A.ok} vs {C['p<0.05']}/{C.ok}, p = {fisher(int(A['p<0.05']), int(A.ok), int(C['p<0.05']), int(C.ok)):.3g}; hit rate: {A['hits(q<0.05,w2>1)']}/{A.ok} vs {C['hits(q<0.05,w2>1)']}/{C.ok}, p = {fisher(int(A['hits(q<0.05,w2>1)']), int(A.ok), int(C['hits(q<0.05,w2>1)']), int(C.ok)):.3g}")
    wide = d[d.status == "ok"].pivot(index="OG", columns="fg", values="hit")
    if "AJE6" in wide:
        ctrl = [c for c in wide.columns if c.startswith(("DERM", "GYMNO"))]
        sp = wide.index[(wide.AJE6 == True) & ~wide[ctrl].fillna(False).astype(bool).any(axis=1)]
        L.append(f"AJE6 hits that are not hits in any control foreground: {len(sp)} of {int(wide.AJE6.sum())}")
if "COCC1" in set(S.fg):
    A = S[S.fg == "COCC1"].iloc[0]; T = S[S.fg.isin(["TERM_UNC", "TERM_BYS", "TERM_CHR", "TERM_AMA"])]
    for _, C in T.iterrows():
        L.append(f"Fisher COCC1 vs {C.fg}, p<0.05 rate: {A['p<0.05']}/{A.ok} vs {C['p<0.05']}/{C.ok}, p = {fisher(int(A['p<0.05']), int(A.ok), int(C['p<0.05']), int(C.ok)):.3g}; hit rate: {A['hits(q<0.05,w2>1)']}/{A.ok} vs {C['hits(q<0.05,w2>1)']}/{C.ok}, p = {fisher(int(A['hits(q<0.05,w2>1)']), int(A.ok), int(C['hits(q<0.05,w2>1)']), int(C.ok)):.3g}")
if "AJE6_STEM" in set(S.fg):
    ctl = S[S.fg.isin(["TERM_UNC", "TERM_BYS", "TERM_CHR", "TERM_AMA"])]
    for c in ("AJE6_STEM", "TERM_HIS", "TERM_BLA", "TERM_PAR"):
        if c in set(S.fg):
            C = S[S.fg == c].iloc[0]; L.append(f"{c}: ok {C.ok}, p<0.05 {C['p<0.05']} ({C['rate_p<0.05']}), hits {C['hits(q<0.05,w2>1)']}; non-dimorphic terminal controls p<0.05 rate range {ctl['rate_p<0.05'].min()}-{ctl['rate_p<0.05'].max()}, hits {ctl['hits(q<0.05,w2>1)'].min()}-{ctl['hits(q<0.05,w2>1)'].max()}")
h = d[d.hit].copy()
if a.annot and os.path.exists(a.annot):
    A_ = pd.read_csv(a.annot, sep="\t")[["OG", "sp_name", "pfam"]]; h = h.merge(A_, on="OG", how="left")
h.sort_values(["fg", "q"]).to_csv(f"{a.res}/branchsite_hits.tsv", sep="\t", index=False)
open(f"{a.res}/branchsite_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
