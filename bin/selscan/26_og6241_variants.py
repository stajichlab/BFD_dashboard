#!/usr/bin/env python3
"""Write region and copy-number variants of the OG0006241 codon alignment for re-running 18_codeml_genetree.py.
Variants (names are OG ids in <out>/aln): V_full9 (drop short s001, s010), V_block9 (codons 1356-1618), V_nterm9 (codons 1-1355),
V_one_s004 / V_one_s006 (one Paracoccidioides copy), V_oneblock_s004 (block only, one copy). All-gap columns are removed after subsetting."""
import os
D = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/orthology/ony53"
src = f"{D}/secretome/aln/OG0006241.codon.phy"; out = f"{D}/og6241"
os.makedirs(f"{out}/aln", exist_ok=True); os.makedirs(f"{out}/lists", exist_ok=True)
L = open(src).read().split("\n")
S = {}
for l in L[1:]:
    if l.strip(): k, s = l.split(None, 1); S[k] = s.strip()
nc = len(next(iter(S.values()))) // 3
V = {"V_full9": (["s001", "s010"], 1, nc), "V_block9": (["s001", "s010"], 1356, 1618), "V_nterm9": (["s001", "s010"], 1, 1355),
     "V_one_s004": (["s001", "s010", "s005", "s006"], 1, nc), "V_one_s006": (["s001", "s010", "s004", "s005"], 1, nc),
     "V_oneblock_s004": (["s001", "s010", "s005", "s006"], 1356, 1618)}
for v, (drop, a, b) in V.items():
    keep = {k: s[(a - 1) * 3:b * 3] for k, s in S.items() if k not in drop}
    cols = [i for i in range(b - a + 1) if any(s[i * 3:i * 3 + 3] != "---" for s in keep.values())]
    keep = {k: "".join(s[i * 3:i * 3 + 3] for i in cols) for k, s in keep.items()}
    with open(f"{out}/aln/{v}.codon.phy", "w") as g:
        g.write(f" {len(keep)} {len(cols) * 3}\n")
        for k, s in keep.items(): g.write(f"{k}  {s}\n")
    open(f"{out}/lists/{v}", "w").write(v + "\n")
    print(v, len(keep), "seqs", len(cols), "codons")
