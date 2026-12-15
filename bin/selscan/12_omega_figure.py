#!/usr/bin/env python3
"""Phase 1 step 12: omega distribution figure. Panel A: whole-gene omega (M0), all ok genes. Panel B: M8 omega_s vs LRT for the 111 M7-M8 q<0.05 genes, by category."""
import argparse, pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ap = argparse.ArgumentParser(); ap.add_argument("--res", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
r = pd.read_csv(f"{a.res}/site_model_results.tsv.gz", sep="\t"); r = r[r.status == "ok"]
c = pd.read_csv(f"{a.res}/m7m8_candidates_by_category.tsv", sep="\t")
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
w = r.omega_M0.clip(lower=0.003)
ax[0].hist(w, bins=np.logspace(np.log10(0.003), np.log10(w.max() * 1.05), 60), color="#4c78a8")
ax[0].set_xscale("log"); ax[0].axvline(w.median(), color="k", ls="--", lw=1)
ax[0].set_xlabel("whole-gene omega (M0), 30 Onygenales"); ax[0].set_ylabel("genes")
ax[0].set_title(f"A. n = {len(w)} single-copy genes; median {w.median():.3f}")
cols = {"positive candidate": "#d62728", "neutral-class": "#7f7f7f", "edge-dependent": "#ff7f0e", "survives, omega_s differs": "#2ca02c", "unresolved": "#1f77b4"}
for k, col in cols.items():
    s = c[c.category == k]
    ax[1].scatter(s.M8_w.clip(upper=25), s.LRT_M7_M8, s=22, color=col, label=f"{k} ({len(s)})", alpha=.85)
ax[1].set_xscale("log"); ax[1].axvline(1.01, color="k", ls=":", lw=1)
ax[1].set_xlabel("M8 omega_s, original alignment (clipped at 25)"); ax[1].set_ylabel("M7-M8 LRT (2 df)")
ax[1].set_title("B. 111 genes with M7-M8 q < 0.05"); ax[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig(f"{a.out}/omega_distribution.png", dpi=150)
print("quantiles omega_M0:", w.quantile([.05, .25, .5, .75, .95]).round(4).to_dict())
