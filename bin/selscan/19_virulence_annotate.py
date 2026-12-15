#!/usr/bin/env python3
"""Phase 3: link selection results to virulence evidence.
PHI-base: best diamond hit per protein (e <= 1e-10, pident >= 30, subject coverage >= 50%); phenotype = last '#' field of the PHI-base header.
  phi_virulence = hit with phenotype reduced_virulence, loss_of_pathogenicity or increased_virulence_(hypervirulence); phi_any = any hit.
OG level (30 taxa): n_members_phi_virulence, phi_genes (gene names of hits), phi_species; secretion: frac_sp from og_secretome.tsv.gz.
Tests: Fisher exact (one-sided, over-representation) of PHI-virulence OGs and of secreted OGs (frac_sp >= 0.5) in each selection category against all screened OGs.
Outputs in --out: og_virulence.tsv.gz (all OGs), selection_virulence_enrichment.txt, selection_candidates_virulence.tsv
"""
import argparse, gzip, os
from collections import defaultdict
import numpy as np, pandas as pd
from math import comb
ap = argparse.ArgumentParser()
for k in ("ony", "out"): ap.add_argument("--" + k, required=True)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
taxa = [l.split("\t")[0] for l in open(f"{a.ony}/ony30/taxa_codeml.tsv")][1:]; T = set(taxa)
VIR = {"reduced_virulence", "loss_of_pathogenicity", "increased_virulence_(hypervirulence)"}
best = {}
for l in open(f"{a.ony}/phibase/phibase_hits.tsv"):
    p = l.rstrip("\n").split("\t"); q, s, pid, scov, ev, bs = p[0], p[1], float(p[2]), float(p[5]), float(p[6]), float(p[7])
    if pid < 30 or scov < 50: continue
    if q not in best or bs > best[q][0]: best[q] = (bs, p[8])
info = {}
for q, (bs, st) in best.items():
    f = st.split("#")   # ACC #PHI:id#gene#taxid#species#phenotype
    info[q] = (f[2] if len(f) > 2 else "", f[4].replace("_", " ") if len(f) > 4 else "", f[5].strip() if len(f) > 5 else "")
print("proteins with a PHI-base hit:", len(info))
mem = {}
with open(f"{a.ony}/results/Results_ony53/Orthogroups/Orthogroups.tsv") as f:
    hdr = f.readline().rstrip("\n").split("\t"); cols = [i for i, h in enumerate(hdr) if h in T]
    for l in f:
        p = l.rstrip("\n").split("\t"); mem[p[0]] = [x.strip() for i in cols if i < len(p) for x in p[i].split(",") if x.strip()]
rows = []
for og, ps in mem.items():
    hit = [q for q in ps if q in info]; vir = [q for q in hit if info[q][2] in VIR]
    rows.append(dict(OG=og, n_members=len(ps), n_phi=len(hit), n_phi_virulence=len(vir),
                     phi_genes=";".join(sorted({info[q][0] for q in hit}))[:200], phi_species=";".join(sorted({info[q][1] for q in hit}))[:200],
                     phi_phenotypes=";".join(sorted({info[q][2] for q in hit}))[:200]))
O = pd.DataFrame(rows)
S = pd.read_csv(f"{a.ony}/secretome/og_secretome.tsv.gz", sep="\t")
O = O.merge(S[["OG", "frac_sp", "frac_extracell", "frac_merops", "frac_cazy"]], on="OG", how="left")
O["phi_virulence"] = O.n_phi_virulence > 0; O["phi_any"] = O.n_phi > 0; O["secreted"] = O.frac_sp >= 0.5
O.to_csv(f"{a.out}/og_virulence.tsv.gz", sep="\t", index=False)
def fisher_gt(k, n, K, N):   # P(X >= k), X ~ hypergeom(N, K, n)
    return sum(comb(K, i) * comb(N - K, n - i) for i in range(k, min(K, n) + 1)) / comb(N, n)
res = pd.read_csv(f"{a.ony}/ony30/results/retest_comparison_categories.tsv", sep="\t")
res = res[res.status == "ok"].merge(O, on="OG", how="left")
bg = res
L = [f"screened genes (site models, ok): {len(bg)}; PHI-virulence OGs {int(bg.phi_virulence.sum())} ({bg.phi_virulence.mean():.3f}); PHI any {int(bg.phi_any.sum())} ({bg.phi_any.mean():.3f}); secreted OGs {int(bg.secreted.sum())} ({bg.secreted.mean():.3f})"]
cats = {"M7-M8 q<0.05 (111)": bg.q_M7_M8 < 0.05, "positive candidate (28)": bg.category == "positive candidate", "survives re-test, M7-M8 q<0.05": (bg.q_M7_M8 < 0.05) & (bg.survive_M7_M8 == True), "edge-dependent (34)": bg.category == "edge-dependent", "neutral-class (41)": bg.category == "neutral-class"}
for name, m in cats.items():
    n = int(m.sum())
    for col, lab in (("phi_virulence", "PHI-virulence"), ("phi_any", "PHI any"), ("secreted", "secreted")):
        k = int(bg.loc[m, col].sum()); K = int(bg[col].sum()); N = len(bg)
        L.append(f"{name}: n = {n}; {lab} {k} ({k / max(n, 1):.3f}) vs all {K / N:.3f}; one-sided Fisher p = {fisher_gt(k, n, K, N):.3g}")
open(f"{a.out}/selection_virulence_enrichment.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
c = bg[bg.q_M7_M8 < 0.05][["OG", "category", "LRT_M7_M8", "q_M7_M8", "M8_w", "sp_name", "n_phi_virulence", "phi_genes", "phi_species", "phi_phenotypes", "frac_sp", "frac_merops", "frac_cazy"]]
c.sort_values(["n_phi_virulence", "q_M7_M8"], ascending=[False, True]).to_csv(f"{a.out}/selection_candidates_virulence.tsv", sep="\t", index=False)
bs = pd.read_csv(f"{a.ony}/ony30bs/results/branchsite_hits_reviewed.tsv", sep="\t").merge(O, on="OG", how="left")
bs[["OG", "fg", "q", "w2_fg", "suspect", "sp_name", "n_phi_virulence", "phi_genes", "phi_species", "phi_phenotypes", "frac_sp"]].to_csv(f"{a.out}/branchsite_hits_virulence.tsv", sep="\t", index=False)
