#!/usr/bin/env python3
"""Phase 1 step 3: choose strict single-copy orthogroups and extract protein + CDS per orthogroup.

Input : OrthoFinder Results_ony53/Orthogroups/Orthogroups.tsv (columns = <LOCUSTAG>.faa), taxa.tsv.
Rule  : an orthogroup is kept when no taxon has more than one copy, it is present in >= MIN_TAXA taxa
        (default 80% of the taxa) and in >= MIN_ONY_FRAC of the Onygenales genera (default 70%).
For each kept orthogroup the protein and its CDS are written to <out>/og/<OG>.prot.fa and <OG>.cds.fa.
A copy is dropped when its CDS cannot be matched to the protein: the CDS (upper-cased) is searched in three
frames; the translated segment must equal the protein, with up to 2% N-codons (X) tolerated (same rule as the Drk1 work).
Outputs: og_selected.tsv (one row per orthogroup: counts), og_members.tsv.gz (OG, taxon, protein, status),
         filter_counts.tsv (how many orthogroups and sequences fall out at each step).
Usage: 03_extract_og.py --of <Results_ony53 dir> --taxa taxa.tsv --out <dir>
"""
import argparse, gzip, os, sys
import pandas as pd

CODON = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                 "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
tr = lambda s: "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def read_fa(p):
    op = gzip.open if str(p).endswith(".gz") else open
    d, n = {}, None
    with op(p, "rt") as f:
        for l in f:
            if l[0] == ">":
                n = l[1:].split()[0]; d[n] = []
            elif n:
                d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


def match_cds(cds, prot):
    """return the CDS segment that encodes prot, or None"""
    cds = cds.upper(); prot = prot.rstrip("*")
    for fr in range(3):
        t = tr(cds[fr:]); i = t.find(prot[:25])
        if i < 0: continue
        seg = t[i:i + len(prot)]
        if len(seg) == len(prot) and all(a == b or a == "X" for a, b in zip(seg, prot)) and seg.count("X") <= 0.02 * len(prot):
            return cds[fr + 3 * i: fr + 3 * (i + len(prot))]
    return None


ap = argparse.ArgumentParser()
ap.add_argument("--of", required=True); ap.add_argument("--taxa", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--min-taxa-frac", type=float, default=0.80); ap.add_argument("--min-ony-frac", type=float, default=0.70)
ap.add_argument("--max-og", type=int, default=0, help="test mode: stop after this many orthogroups")
a = ap.parse_args()
os.makedirs(f"{a.out}/og", exist_ok=True)
taxa = pd.read_csv(a.taxa, sep="\t").set_index("LOCUSTAG")
og = pd.read_csv(f"{a.of}/Orthogroups/Orthogroups.tsv", sep="\t", dtype=str).fillna("")
og.columns = [c.replace(".faa", "") for c in og.columns]
tcols = [c for c in og.columns if c in taxa.index]
ony = [c for c in tcols if taxa.loc[c, "group"] == "Onygenales"]
ony_gen = {}
for c in ony: ony_gen.setdefault(taxa.loc[c, "GENUS"], []).append(c)
counts = og[tcols].apply(lambda col: col.map(lambda x: len([y for y in x.split(", ") if y])))
n_taxa = len(tcols)
fc = [("orthogroups total", len(og))]
sc = counts.max(axis=1) <= 1
fc.append(("strict single-copy (no taxon has >1 copy)", int(sc.sum())))
pres = (counts > 0).sum(axis=1)
ok1 = sc & (pres >= a.min_taxa_frac * n_taxa)
fc.append((f"... and present in >= {a.min_taxa_frac:.0%} of {n_taxa} taxa", int(ok1.sum())))
gen_pres = pd.concat([(counts[cs] > 0).any(axis=1).astype(int) for cs in ony_gen.values()], axis=1).sum(axis=1)
ok2 = ok1 & (gen_pres >= a.min_ony_frac * len(ony_gen))
fc.append((f"... and in >= {a.min_ony_frac:.0%} of {len(ony_gen)} Onygenales genera", int(ok2.sum())))
sel = og[ok2].copy()
if a.max_og: sel = sel.head(a.max_og)
print(fc, flush=True)

# sequences: read per-genome files once
need = {}
for _, r in sel.iterrows():
    for c in tcols:
        if r[c]: need.setdefault(c, {})[r[c]] = r["Orthogroup"]
prot_by, cds_by = {}, {}
for i, c in enumerate(tcols):
    if c not in need: continue
    pf = taxa.loc[c, "prot"]; cf = taxa.loc[c, "cds"]
    P = read_fa(pf); C = read_fa(cf)
    prot_by[c] = {k: P[k] for k in need[c] if k in P}
    cds_by[c] = {k: C[k] for k in need[c] if k in C}
    print(f"read {c} ({i + 1}/{len(tcols)})", flush=True)

members, kept = [], {}
for _, r in sel.iterrows():
    o = r["Orthogroup"]; good = []
    for c in tcols:
        pid = r[c]
        if not pid: continue
        p = prot_by[c].get(pid); cd = cds_by[c].get(pid)
        if p is None: members.append((o, c, pid, "protein not found")); continue
        if cd is None: members.append((o, c, pid, "no CDS")); continue
        seg = match_cds(cd, p)
        if seg is None: members.append((o, c, pid, "CDS does not match protein")); continue
        members.append((o, c, pid, "ok")); good.append((c, pid, p.rstrip("*"), seg))
    kept[o] = good
    with open(f"{a.out}/og/{o}.prot.fa", "w") as fp, open(f"{a.out}/og/{o}.cds.fa", "w") as fc_:
        for c, pid, p, seg in good:
            fp.write(f">{c}|{pid}\n{p}\n"); fc_.write(f">{c}|{pid}\n{seg}\n")
m = pd.DataFrame(members, columns=["OG", "taxon", "protein", "status"])
m.to_csv(f"{a.out}/og_members.tsv.gz", sep="\t", index=False)
fc.append(("sequences checked", len(m)))
for s, n in m.status.value_counts().items(): fc.append((f"sequences: {s}", int(n)))
pd.DataFrame(fc, columns=["step", "n"]).to_csv(f"{a.out}/filter_counts.tsv", sep="\t", index=False)
summ = pd.DataFrame([(o, len(g)) for o, g in kept.items()], columns=["OG", "n_ok"])
summ.to_csv(f"{a.out}/og_selected.tsv", sep="\t", index=False)
print(m.status.value_counts().to_dict())
