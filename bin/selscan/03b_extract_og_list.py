#!/usr/bin/env python3
"""Phase 3 step 1b: extract protein + CDS for secreted orthogroups, ALL copies (paralogs allowed), 30 codeml taxa only.
Selection from <secretome>/og_secretome.tsv.gz (16_secretome_ogs.py): frac_sp >= --min-frac-sp, n_taxa >= --min-taxa, max_copies <= --max-copies,
and not already in the single-copy screen (<ony30>/aln/<OG>.codon.phy).
CDS check is the same as 03 (CDS must translate to the protein, <= 2% X). Headers are <taxon>|<protein>.
Outputs: <out>/og/<OG>.{prot,cds}.fa, <out>/og_list.txt, <out>/lists/chunk_NN (--chunk OGs per list), <out>/og_members.tsv.gz
"""
import argparse, csv, gzip, os
CODON = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"], "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
tr = lambda s: "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))
def read_fa(p):
    op = gzip.open if str(p).endswith(".gz") else open
    d, n = {}, None
    with op(p, "rt") as f:
        for l in f:
            if l[0] == ">": n = l[1:].split()[0]; d[n] = []
            elif n: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}
def match_cds(cds, prot):
    cds = cds.upper(); prot = prot.rstrip("*")
    for fr in range(3):
        t = tr(cds[fr:]); i = t.find(prot[:25])
        if i < 0: continue
        seg = t[i:i + len(prot)]
        if len(seg) == len(prot) and all(a == b or a == "X" for a, b in zip(seg, prot)) and seg.count("X") <= 0.02 * len(prot): return cds[fr + 3 * i: fr + 3 * (i + len(prot))]
    return None
ap = argparse.ArgumentParser()
for k in ("ony", "taxa", "out"): ap.add_argument("--" + k, required=True)
ap.add_argument("--min-frac-sp", type=float, default=0.5); ap.add_argument("--min-taxa", type=int, default=8); ap.add_argument("--max-copies", type=int, default=3)
ap.add_argument("--chunk", type=int, default=5)
a = ap.parse_args(); os.makedirs(f"{a.out}/og", exist_ok=True); os.makedirs(f"{a.out}/lists", exist_ok=True)
taxa = {r["LOCUSTAG"]: r for r in csv.DictReader(open(a.taxa), delimiter="\t")}
sel = []
with gzip.open(f"{a.ony}/secretome/og_secretome.tsv.gz", "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if float(r["frac_sp"]) >= a.min_frac_sp and int(r["n_taxa"]) >= a.min_taxa and int(r["max_copies"]) <= a.max_copies and not os.path.exists(f"{a.ony}/ony30/aln/{r['OG']}.codon.phy"):
            sel.append(r["OG"])
print("selected OGs:", len(sel), flush=True)
S = set(sel); need = {}
with open(f"{a.ony}/results/Results_ony53/Orthogroups/Orthogroups.tsv") as f:
    hdr = f.readline().rstrip("\n").split("\t"); cols = {i: h for i, h in enumerate(hdr) if h in taxa}
    for l in f:
        p = l.rstrip("\n").split("\t")
        if p[0] not in S: continue
        for i, t in cols.items():
            if i < len(p):
                for x in p[i].split(","):
                    if x.strip(): need.setdefault(t, {})[x.strip()] = p[0]
P, C = {}, {}
for t, d in need.items():
    pf, cf = read_fa(taxa[t]["prot"]), read_fa(taxa[t]["cds"])
    P[t] = {k: pf[k] for k in d if k in pf}; C[t] = {k: cf[k] for k in d if k in cf}
good = {o: [] for o in sel}; stat = []
for t, d in need.items():
    for pid, og in d.items():
        if pid not in P[t]: stat.append((og, t, pid, "protein not found")); continue
        if pid not in C[t]: stat.append((og, t, pid, "no CDS")); continue
        seg = match_cds(C[t][pid], P[t][pid])
        if seg is None: stat.append((og, t, pid, "CDS does not match protein")); continue
        stat.append((og, t, pid, "ok")); good[og].append((t, pid, P[t][pid].rstrip("*"), seg))
keep = []
for og in sel:
    g = sorted(good[og])
    if not g: continue
    keep.append(og)
    with open(f"{a.out}/og/{og}.prot.fa", "w") as fp, open(f"{a.out}/og/{og}.cds.fa", "w") as fc:
        for t, pid, p, s in g: fp.write(f">{t}|{pid}\n{p}\n"); fc.write(f">{t}|{pid}\n{s}\n")
with gzip.open(f"{a.out}/og_members.tsv.gz", "wt") as g:
    g.write("OG\ttaxon\tprotein\tstatus\n")
    for r in stat: g.write("\t".join(r) + "\n")
open(f"{a.out}/og_list.txt", "w").write("\n".join(keep) + "\n")
for i in range(0, len(keep), a.chunk): open(f"{a.out}/lists/chunk_{i // a.chunk:03d}", "w").write("\n".join(keep[i:i + a.chunk]) + "\n")
from collections import Counter
print("sequences:", dict(Counter(s[3] for s in stat)), " OGs written:", len(keep), " chunks:", (len(keep) + a.chunk - 1) // a.chunk)
