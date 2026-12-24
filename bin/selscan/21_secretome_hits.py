#!/usr/bin/env python3
"""Phase 3: annotate the secreted-OG site-model hits. For each OG with M7-M8 q < 0.05 (or p < 0.05 if --all-p): BEB sites and their distance to the alignment ends,
member count, PHI-base genes/phenotypes (virulence/og_virulence.tsv.gz), CAZy families, MEROPS ids, Pfam domains of the member proteins (counts), Swiss-Prot name of the first member.
Output: <res>/secretome_hits_annotated.tsv
"""
import argparse, gzip, os
from collections import Counter
import numpy as np, pandas as pd, pyarrow.parquet as pq
ap = argparse.ArgumentParser()
for k in ("ony", "tables"): ap.add_argument("--" + k, required=True)
a = ap.parse_args()
S = f"{a.ony}/secretome"
r = pd.read_csv(f"{S}/results/site_model_results.tsv.gz", sep="\t"); r = r[r.status == "ok"]
V = pd.read_csv(f"{a.ony}/virulence/og_virulence.tsv.gz", sep="\t")[["OG", "n_phi", "n_phi_virulence", "phi_genes", "phi_species", "phi_phenotypes", "frac_sp", "frac_merops", "frac_cazy"]]
h = r[r.q_M7_M8 < 0.05].merge(V, on="OG", how="left").copy()
def edge(row):
    s = row.BEB_sites_M8
    if not isinstance(s, str) or not s: return ""
    pos = [int("".join(c for c in x.split(":")[0] if c.isdigit())) for x in s.split(";")]
    return f"{sum(1 for p in pos if p <= 20 or p > row.n_codons - 20)}/{len(pos)}"
h["BEB_near_end"] = h.apply(edge, axis=1)
names = {og: [l.rstrip("\n").split("\t")[1].split("|")[1] for l in open(f"{S}/aln/{og}.names")] for og in h.OG}
allp = {p for v in names.values() for p in v}; taxa = sorted({p.split("_")[0] for p in allp})
def tab(name, cols):
    t = pq.read_table(f"{a.tables}/{name}.parquet", columns=cols, filters=[("protein_id", "in", sorted(allp))] if name == "pfam" else [("species_prefix", "in", taxa)]).to_pydict(); return t
caz = tab("cazy.overview", ["protein_id", "cazyme_fam"]); mer = tab("merops", ["protein_id", "merops_id", "evalue"]); pf = tab("pfam", ["protein_id", "pfam_id", "domain_i_evalue"])
cz, me, pfm = {}, {}, {}
for p, f in zip(caz["protein_id"], caz["cazyme_fam"]):
    if p in allp and f and f != "-": cz.setdefault(p, []).append(f.split("(")[0])
for p, m, e in zip(mer["protein_id"], mer["merops_id"], mer["evalue"]):
    if p in allp and e is not None and e <= 1e-10: me.setdefault(p, []).append(m)
for p, d, e in zip(pf["protein_id"], pf["pfam_id"], pf["domain_i_evalue"]):
    if e is not None and e <= 1e-5: pfm.setdefault(p, []).append(d)
try:
    sw = pq.read_table(f"{a.tables}/swissprot_best.parquet", filters=[("protein_id", "in", sorted(allp))]).to_pydict()
    kn = [k for k in sw if "name" in k.lower() or "desc" in k.lower() or "title" in k.lower()]
    swn = {p: " ".join(str(sw[kn[0]][i]) for _ in [0]) for i, p in enumerate(sw["protein_id"])} if kn else {}
except Exception as e: swn = {}
cols = {}
for og in h.OG:
    ps = names[og]
    cols[og] = dict(n_members=len(ps), CAZy=";".join(f"{k}x{v}" for k, v in Counter(x for p in ps for x in cz.get(p, [])).most_common(3)),
                    MEROPS=";".join(f"{k}x{v}" for k, v in Counter(x for p in ps for x in set(me.get(p, []))).most_common(3)),
                    Pfam=";".join(f"{k}x{v}" for k, v in Counter(x for p in ps for x in set(pfm.get(p, []))).most_common(4)),
                    swissprot=next((swn[p] for p in ps if p in swn), ""))
h = h.join(pd.DataFrame.from_dict(cols, orient="index"), on="OG")
keep = ["OG", "n_taxa", "n_members", "n_codons", "omega_M0", "LRT_M7_M8", "q_M7_M8", "M8_w", "M8_p1", "BEB_sites_M8", "BEB_near_end", "frac_sp", "CAZy", "MEROPS", "Pfam", "swissprot", "n_phi_virulence", "phi_genes", "phi_phenotypes"]
h[keep].sort_values("q_M7_M8").to_csv(f"{S}/results/secretome_hits_annotated.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 50)
print(h[keep].sort_values("q_M7_M8").drop(columns=["BEB_sites_M8"]).to_string())
