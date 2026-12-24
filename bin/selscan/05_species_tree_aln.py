#!/usr/bin/env python3
"""Phase 1 step 5a: concatenated alignment for the species tree (to be run with IQ-TREE).
Orthogroups: strict single-copy (no taxon has >1 copy), present in >= MIN_TAXA of the taxa, alignment present in the OrthoFinder
MultipleSequenceAlignments folder. The first N_OG by orthogroup number are used (lowest numbers = largest, most conserved groups; no random numbers).
Each OrthoFinder gene alignment is used as is; columns with > 50% gaps are removed; a missing taxon is filled with gaps.
Outputs: concat.faa, partitions.txt, og_used.tsv in --out."""
import argparse, os
import pandas as pd
ap = argparse.ArgumentParser()
ap.add_argument("--of", required=True); ap.add_argument("--taxa", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--n-og", type=int, default=400); ap.add_argument("--min-taxa", type=int, default=50)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
taxa = pd.read_csv(a.taxa, sep="\t").LOCUSTAG.tolist()
og = pd.read_csv(f"{a.of}/Orthogroups/Orthogroups.tsv", sep="\t", dtype=str).fillna("")
cnt = og[taxa].apply(lambda c: c.map(lambda x: len([y for y in x.split(", ") if y])))
ok = og[(cnt.max(axis=1) <= 1) & ((cnt > 0).sum(axis=1) >= a.min_taxa)].sort_values("Orthogroup")
seqs = {t: [] for t in taxa}; used = []; part = []; pos = 0
for o in ok.Orthogroup:
    f = f"{a.of}/MultipleSequenceAlignments/{o}.fa"
    if not os.path.exists(f): continue
    d, n = {}, None
    for l in open(f):
        if l[0] == ">": n = l[1:].strip(); d[n] = []
        elif n: d[n].append(l.strip())
    d = {k[:8]: "".join(v) for k, v in d.items()}
    L = len(next(iter(d.values())))
    keep = [j for j in range(L) if sum(d[t][j] == "-" for t in d) / len(d) <= 0.5]
    if len(keep) < 100: continue
    for t in taxa: seqs[t].append("".join(d[t][j] for j in keep) if t in d else "-" * len(keep))
    part.append(f"LG, {o} = {pos + 1}-{pos + len(keep)}"); pos += len(keep); used.append((o, len(d), len(keep)))
    if len(used) >= a.n_og: break
with open(f"{a.out}/concat.faa", "w") as f:
    for t in taxa: f.write(f">{t}\n{''.join(seqs[t])}\n")
open(f"{a.out}/partitions.txt", "w").write("\n".join(part) + "\n")
pd.DataFrame(used, columns=["OG", "n_taxa", "columns"]).to_csv(f"{a.out}/og_used.tsv", sep="\t", index=False)
print(len(used), "orthogroups,", pos, "columns,", len(taxa), "taxa")
