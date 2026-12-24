#!/usr/bin/env python3
"""Phase 1 step 7: collect codeml site-model results, FDR, omega distribution.
Input : <dir>/codeml_res/*.tsv (from 06_codeml_sites.py), <dir>/subset_stats.tsv
Output: <out>/site_model_results.tsv.gz (all genes, with q-values), <out>/summary.txt, <out>/omega_distribution.tsv
Tests : M7 vs M8 and M1a vs M2a, likelihood ratio, chi-square 2 df (p = exp(-LRT/2)). Benjamini-Hochberg q within each test over all genes
        with status ok. A negative LRT below -0.1 is an optimizer failure: flagged, set to non-significant and counted; smaller negatives are noise and clipped to 0. Hits are reported at q < 0.05 and q < 0.01;
        they are CANDIDATES until the artefact checks (README step 8) are done.
"""
import argparse, glob, gzip, os
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("--dir", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
fs = [f for f in sorted(glob.glob(f"{a.dir}/codeml_res/*.tsv")) if os.path.getsize(f) > 0 and len(open(f).readlines()) > 1]
d = pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True)
d = d.drop_duplicates("OG", keep="last")
n_all = len(d); ok = d[d.status == "ok"].copy()
NEG_TOL = 0.1   # a nested model cannot fit worse; deviations below this are numerical noise, larger ones are optimizer failures
neg = {t: int((ok[t] < -NEG_TOL).sum()) for t in ("LRT_M7_M8", "LRT_M1a_M2a")}
ok["optimizer_failure"] = (ok.LRT_M7_M8 < -NEG_TOL) | (ok.LRT_M1a_M2a < -NEG_TOL)
for t, p in (("LRT_M7_M8", "p_M7_M8"), ("LRT_M1a_M2a", "p_M1a_M2a")):
    ok[t] = ok[t].clip(lower=0)
    ok.loc[ok.optimizer_failure, t] = 0          # failed fits are counted as non-significant
    ok[p] = np.exp(-ok[t] / 2)
    pv = ok[p].values; o = np.argsort(pv); m = len(pv); q = np.empty(m)
    q[o] = np.minimum.accumulate((pv[o] * m / np.arange(1, m + 1))[::-1])[::-1]; ok["q_" + p[2:]] = np.minimum(q, 1)
ok["beb_n"] = ok.BEB_sites_M8.fillna("").map(lambda s: len([x for x in s.split(";") if x]))
ok.to_csv(f"{a.out}/site_model_results.tsv.gz", sep="\t", index=False)
om = ok.omega_M0.describe(percentiles=[.05, .25, .5, .75, .95])
om.to_csv(f"{a.out}/omega_distribution.tsv", sep="\t", header=["omega_M0"])
L = [f"genes in result files: {n_all}; status ok: {len(ok)}; other: {n_all - len(ok)} ({d[d.status != 'ok'].status.value_counts().to_dict()})",
     f"LRT below -{NEG_TOL} (optimizer failure, set to non-significant): {neg}; genes flagged: {int(ok.optimizer_failure.sum())}; smaller negative values are clipped to 0 as numerical noise",
     f"omega_M0 (whole-gene, {int(ok.n_taxa.median())} taxa median): median {om['50%']:.4f}, 5-95% {om['5%']:.4f}-{om['95%']:.4f}",
     f"tree_length_dS: median {ok.tree_length_dS.median():.1f}; genes with dS tree length > 50: {(ok.tree_length_dS > 50).sum()}"]
for t in ("M7_M8", "M1a_M2a"):
    for qq in (0.05, 0.01):
        L.append(f"{t}: p < 0.05 uncorrected {(ok['p_' + t] < 0.05).sum()}; q < {qq}: {(ok['q_' + t] < qq).sum()}")
L.append(f"M7-M8 q < 0.05 with at least one BEB site (P > 0.95): {((ok.q_M7_M8 < 0.05) & (ok.beb_n > 0)).sum()}")
L.append(f"M2a omega2 > 1 and M1a-M2a q < 0.05: {((ok.q_M1a_M2a < 0.05) & (ok.M2a_w2 > 1)).sum()}")
open(f"{a.out}/summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
