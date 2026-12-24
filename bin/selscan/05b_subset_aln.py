#!/usr/bin/env python3
"""Phase 1 step 5b: restrict the codon alignments to the codeml taxa and re-apply the column filters.
Reason (from the codeml benchmark, README step 6): with Eurotiales and Chaetothyriales the fitted dS tree length was 34 (saturated)
and one gene took about 40 min. The codeml screen uses the Onygenales only, one genome per genus, without Ascosphaera and Arachnomyces
(their placement in the species tree is doubtful, README step 5).
Input : <dir>/aln/<OG>.codon.phy, .names ; taxa file (taxa.tsv). Output: <out>/aln/<OG>.codon.phy, .names (sXXX, taxon|protein, masked codons),
        <out>/aln/<OG>.cols (indices of the kept columns in the input alignment, 0-based codons), <out>/subset_stats.tsv, <out>/taxa_codeml.tsv.
Rules : keep taxa in the list; remove codon columns with > 50% gaps or all gaps; require >= MIN_SEQ sequences and >= 150 codons.
"""
import argparse, os, pandas as pd
ap = argparse.ArgumentParser()
ap.add_argument("--dir", required=True); ap.add_argument("--taxa", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--min-seq", type=int, default=24)
a = ap.parse_args(); os.makedirs(f"{a.out}/aln", exist_ok=True)
t = pd.read_csv(a.taxa, sep="\t")
o = t[(t.group == "Onygenales") & (~t.GENUS.isin(["Ascosphaera", "Arachnomyces"]))].sort_values(["GENUS", "complete_pct", "contig_count", "LOCUSTAG"], ascending=[True, False, True, True])
o = o.groupby("GENUS").head(1)
o.to_csv(f"{a.out}/taxa_codeml.tsv", sep="\t", index=False)
keep_t = set(o.LOCUSTAG); print(len(keep_t), "taxa")
rows = []
for f in sorted(os.listdir(f"{a.dir}/aln")):
    if not f.endswith(".codon.phy"): continue
    og = f[:-10]
    L = open(f"{a.dir}/aln/{f}").read().split("\n")
    n, nt = map(int, L[0].split())
    seq = {}
    for x in L[1:]:
        if x.strip(): k, s = x.split(None, 1); seq[k] = s.strip()
    nm = [l.rstrip("\n").split("\t") for l in open(f"{a.dir}/aln/{og}.names")]
    sel = [(k, name, m) for k, name, m in nm if name.split("|")[0] in keep_t]
    if len(sel) < a.min_seq: rows.append((og, len(nm), len(sel), 0, "fail: too few taxa")); continue
    nc = nt // 3
    cod = {k: [seq[k][3 * j:3 * j + 3] for j in range(nc)] for k, _, _ in sel}
    kept = [j for j in range(nc) if sum(cod[k][j] == "---" for k in cod) / len(cod) <= 0.5]
    stop = [j for j in kept if any(cod[k][j] in ("TAA", "TAG", "TGA") for k in cod)]
    kept = [j for j in kept if j not in set(stop)]
    if len(kept) < 150: rows.append((og, len(nm), len(sel), len(kept), "fail: too few codons")); continue
    with open(f"{a.out}/aln/{og}.codon.phy", "w") as g:
        g.write(f" {len(sel)} {3 * len(kept)}\n")
        for i, (k, _, _) in enumerate(sel): g.write(f"s{i:03d}  " + "".join(cod[k][j] for j in kept) + "\n")
    with open(f"{a.out}/aln/{og}.names", "w") as g:
        for i, (k, name, m) in enumerate(sel): g.write(f"s{i:03d}\t{name}\t{m}\n")
    open(f"{a.out}/aln/{og}.cols", "w").write(",".join(map(str, kept)) + "\n")
    rows.append((og, len(nm), len(sel), len(kept), "ok"))
pd.DataFrame(rows, columns=["OG", "n_in", "n_taxa", "codons", "status"]).to_csv(f"{a.out}/subset_stats.tsv", sep="\t", index=False)
d = pd.DataFrame(rows, columns=["OG", "n_in", "n_taxa", "codons", "status"])
print(d.status.value_counts().to_dict()); print(d[d.status == "ok"][["n_taxa", "codons"]].describe().loc[["min", "50%", "max"]])
