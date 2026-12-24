#!/usr/bin/env python3
"""Phase 1 step 11: final categories for the M7-M8 candidates, candidate table, Pfam enrichment.
Input : <res>/retest_comparison.tsv (09), <res>/og_annotation.tsv.gz (08)
Categories for genes with M7-M8 q < 0.05 (original screen):
  edge-dependent        : re-test p >= 0.05 on the edge-trimmed alignment
  neutral-class         : survives re-test, and omega_s <= 1.01 in the original and in the re-test (extra M8 class at omega = 1)
  positive candidate    : survives re-test and omega_s > 1.01 in both the original and the re-test
  survives, omega_s differs : survives re-test, omega_s > 1.01 in one of the two fits only
  unresolved            : re-test timeout or no re-test
The 1.01 cut and the use of omega_s were chosen after seeing the omega_s distribution (README step 7b). Candidates are not confirmed positive selection.
Pfam enrichment: Fisher's exact test (one-sided, over-representation) of each Pfam family among the reference proteins of positive candidates against all
screened genes; domain families present in >= 3 candidates only; Benjamini-Hochberg over tested families.
"""
import argparse, re
import numpy as np, pandas as pd
from math import comb
ap = argparse.ArgumentParser(); ap.add_argument("--res", required=True); a = ap.parse_args()
M = pd.read_csv(f"{a.res}/retest_comparison.tsv", sep="\t")
A = pd.read_csv(f"{a.res}/og_annotation.tsv.gz", sep="\t")
M = M.merge(A[["OG", "ref_taxon", "ref_protein", "sp_entry", "sp_name", "sp_pident", "sp_qcov", "pfam", "ref_masked", "mean_masked", "frac_seq_masked"]], on="OG", how="left")
# omega_s in the re-test: read from the retest tables
import glob, os
fs = [f for f in glob.glob(f"{a.res}/../../ony30trim/codeml_res/[tu]*.tsv") if os.path.getsize(f) > 0]
T = pd.concat([pd.read_csv(f, sep="\t") for f in fs]).drop_duplicates("OG", keep="last")[["OG", "M8_w", "M8_p1"]].rename(columns={"M8_w": "M8_w_trim", "M8_p1": "M8_p1_trim"})
M = M.merge(T, on="OG", how="left")
c = M[M.q_M7_M8 < 0.05].copy()
def cat(r):
    if r.retest_status != "ok": return "unresolved"
    if not r.survive_M7_M8: return "edge-dependent"
    o, t = r.M8_w > 1.01, r.M8_w_trim > 1.01
    return "positive candidate" if (o and t) else ("neutral-class" if not (o or t) else "survives, omega_s differs")
c["category"] = c.apply(cat, axis=1)
M = M.merge(c[["OG", "category"]], on="OG", how="left")
M.to_csv(f"{a.res}/retest_comparison_categories.tsv", sep="\t", index=False)
cols = ["OG", "category", "n_taxa", "n_codons", "omega_M0", "LRT_M7_M8", "q_M7_M8", "LRT_M7_M8_trim", "p_M7_M8_trim", "M8_w", "M8_p1", "M8_w_trim", "beb_total", "beb_edge", "ref_taxon", "ref_protein", "sp_entry", "sp_name", "sp_pident", "sp_qcov", "pfam", "ref_masked", "mean_masked"]
c.sort_values(["category", "q_M7_M8"])[cols].to_csv(f"{a.res}/m7m8_candidates_by_category.tsv", sep="\t", index=False)
L = [f"M7-M8 q < 0.05: {len(c)} genes", str(c.category.value_counts().to_string())]
pos = c[c.category == "positive candidate"]
L.append(f"positive candidates: {len(pos)}; with BEB sites (P > 0.95): {(pos.beb_total > 0).sum()}; median omega_s {pos.M8_w.median():.2f}; median site fraction {pos.M8_p1.median():.3f}; sites within 20 codons of original end: {int(pos.beb_edge.sum())} of {int(pos.beb_total.sum())}")
# Pfam enrichment
def fams(s): return set(re.findall(r"([A-Za-z0-9_\-\.]+)\(PF\d+\)", s)) if isinstance(s, str) else set()
bg = M[M.status == "ok"]; N = len(bg); K = len(pos)
bgc = {}; pc = {}
for s in bg.pfam: 
    for f in fams(s): bgc[f] = bgc.get(f, 0) + 1
for s in pos.pfam:
    for f in fams(s): pc[f] = pc.get(f, 0) + 1
rows = []
for f, k in pc.items():
    if k < 3: continue
    m = bgc[f]; p = sum(comb(m, i) * comb(N - m, K - i) for i in range(k, min(m, K) + 1)) / comb(N, K)
    rows.append((f, k, K, m, N, p))
E = pd.DataFrame(rows, columns=["pfam", "in_candidates", "n_candidates", "in_all", "n_all", "p"]).sort_values("p")
if len(E):
    q = E.p.values * len(E) / np.arange(1, len(E) + 1); E["q"] = np.minimum.accumulate(q[::-1])[::-1].clip(max=1)
E.to_csv(f"{a.res}/pfam_enrichment_positive_candidates.tsv", sep="\t", index=False)
L.append(f"Pfam families present in >= 3 positive candidates: {len(E)}; best p {E.p.min() if len(E) else 'NA'}; families with q < 0.05: {int((E.q < 0.05).sum()) if len(E) else 0}")
open(f"{a.res}/final_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
