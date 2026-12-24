#!/usr/bin/env python3
"""Phase 1 step 9: compare the original screen with the edge-trimmed re-test (05c + 06 on ony30trim).
Criterion fixed before the re-test results were read: a candidate SURVIVES if its M7-M8 p-value on the trimmed alignment is < 0.05.
(M1a-M2a candidates: survive if the re-test M1a-M2a p < 0.05.)  Genes with a re-test timeout or no re-test are reported separately.
Edge test: BEB sites (P > 0.95) within 20 codons of an end of the ORIGINAL alignment, for survivors and non-survivors.
Input : <res>/site_model_results.tsv.gz, <ony>/ony30trim/codeml_res/t*.tsv ; Output: <res>/retest_comparison.tsv, <res>/retest_summary.txt
"""
import argparse, glob, os, re
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--res", required=True); ap.add_argument("--trim", required=True)
a = ap.parse_args()
R = pd.read_csv(f"{a.res}/site_model_results.tsv.gz", sep="\t")
fs = [f for f in glob.glob(f"{a.trim}/codeml_res/[tu]*.tsv") if os.path.getsize(f) > 0]
T = pd.concat([pd.read_csv(f, sep="\t") for f in fs]).drop_duplicates("OG", keep="last")
Tok = T[T.status == "ok"].copy()
for t, p in (("LRT_M7_M8", "p_M7_M8"), ("LRT_M1a_M2a", "p_M1a_M2a")):
    Tok[t] = Tok[t].clip(lower=0); Tok[p] = np.exp(-Tok[t] / 2)
Tok = Tok[["OG", "n_codons", "LRT_M7_M8", "p_M7_M8", "LRT_M1a_M2a", "p_M1a_M2a", "BEB_sites_M8", "omega_M0"]].add_suffix("_trim").rename(columns={"OG_trim": "OG"})
M = R.merge(Tok, on="OG", how="left")
M["retest_status"] = np.where(M.OG.isin(Tok.OG), "ok", np.where(M.OG.isin(T[T.status != "ok"].OG), "timeout/failed", "not re-tested"))


def edge_frac(r):
    s = [int(re.match(r"(\d+)", x).group(1)) for x in str(r.BEB_sites_M8).split(";") if x and x != "nan"]
    return (sum(j <= 20 or j > r.n_codons - 20 for j in s), len(s))


e = M.apply(edge_frac, axis=1, result_type="expand"); M["beb_edge"] = e[0]; M["beb_total"] = e[1]
M["cand_M7_M8"] = M.q_M7_M8 < 0.05; M["cand_M1a_M2a"] = M.q_M1a_M2a < 0.05
M["survive_M7_M8"] = M.cand_M7_M8 & (M.p_M7_M8_trim < 0.05)
M["survive_M1a_M2a"] = M.cand_M1a_M2a & (M.p_M1a_M2a_trim < 0.05)
M.to_csv(f"{a.res}/retest_comparison.tsv", sep="\t", index=False)
L = []
c = M[M.cand_M7_M8]
L.append(f"M7-M8 candidates (q < 0.05): {len(c)}; re-test status: {c.retest_status.value_counts().to_dict()}")
cc = c[c.retest_status == "ok"]
L.append(f"  survive (re-test p < 0.05): {cc.survive_M7_M8.sum()} of {len(cc)}; do not survive: {(~cc.survive_M7_M8).sum()}")
L.append(f"  re-test q-style check: median original LRT {cc.LRT_M7_M8.median():.1f}, median re-test LRT {cc.LRT_M7_M8_trim.median():.1f}")
for name, g in (("survivors", cc[cc.survive_M7_M8]), ("non-survivors", cc[~cc.survive_M7_M8])):
    L.append(f"  {name}: genes with BEB sites {int((g.beb_total > 0).sum())}; BEB sites {int(g.beb_total.sum())}, within 20 codons of an original end {int(g.beb_edge.sum())}")
c2 = M[M.cand_M1a_M2a]
L.append(f"M1a-M2a candidates (q < 0.05): {len(c2)}; survive {int(c2.survive_M1a_M2a.sum())}; status {c2.retest_status.value_counts().to_dict()}")
p05 = M[(M.p_M7_M8 < 0.05)]
L.append(f"all genes with original M7-M8 p < 0.05: {len(p05)}; re-tested ok {int((p05.retest_status == 'ok').sum())}; re-test p < 0.05: {int((p05.p_M7_M8_trim < 0.05).sum())}")
open(f"{a.res}/retest_summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
