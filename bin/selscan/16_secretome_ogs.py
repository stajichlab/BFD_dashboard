#!/usr/bin/env python3
"""Phase 3 step 1: annotate proteins of the 30 codeml taxa (secretion, MEROPS, CAZy) and classify all OrthoFinder orthogroups.
Sources (BFD_function_full/tables, parquet): signalp.signal_peptide (a row = signal peptide predicted), deeploc (localizations), merops (hit evalue <= 1e-10), cazy.overview (cazyme_fam != '-').
Per OG (members restricted to the 30 taxa): n_taxa, n_proteins, max_copies, frac_sp (SignalP), frac_extracell (DeepLoc 'Extracellular'), frac_merops, frac_cazy.
Output: <out>/protein_annot.tsv.gz, <out>/og_secretome.tsv.gz, <out>/summary.txt
Uses pyarrow and csv only (pandas does not import on some compute nodes).
"""
import argparse, csv, gzip, os
import pyarrow.parquet as pq
ap = argparse.ArgumentParser()
ap.add_argument("--ony", required=True); ap.add_argument("--tables", required=True); ap.add_argument("--taxa", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
taxa = [r["LOCUSTAG"] for r in csv.DictReader(open(a.taxa), delimiter="\t")]
T = set(taxa)
og_members = {}
with open(f"{a.ony}/results/Results_ony53/Orthogroups/Orthogroups.tsv") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    cols = [i for i, h in enumerate(hdr) if h in T]
    for l in f:
        p = l.rstrip("\n").split("\t")
        mem = {hdr[i]: [x.strip() for x in p[i].split(",") if x.strip()] for i in cols if i < len(p) and p[i].strip()}
        if mem: og_members[p[0]] = mem
print("OGs with >= 1 protein in the 30 taxa:", len(og_members))
prot = {x for m in og_members.values() for v in m.values() for x in v}
def load(name, cols, keep):
    t = pq.read_table(f"{a.tables}/{name}.parquet", columns=cols, filters=[("species_prefix", "in", taxa)])
    d = t.to_pydict(); return d
sp = set(load("signalp.signal_peptide", ["species_prefix", "protein_id"], None)["protein_id"])
d = load("deeploc", ["species_prefix", "protein_id", "localizations"], None)
ext = {p for p, l in zip(d["protein_id"], d["localizations"]) if l and "Extracellular" in l}
d = load("merops", ["species_prefix", "protein_id", "evalue"], None)
mer = {p for p, e in zip(d["protein_id"], d["evalue"]) if e is not None and e <= 1e-10}
d = load("cazy.overview", ["species_prefix", "protein_id", "cazyme_fam"], None)
caz = {p for p, c in zip(d["protein_id"], d["cazyme_fam"]) if c and c != "-"}
with gzip.open(f"{a.out}/protein_annot.tsv.gz", "wt") as g:
    g.write("protein\tsignalp\textracellular\tmerops\tcazy\n")
    for p in sorted(prot): g.write(f"{p}\t{int(p in sp)}\t{int(p in ext)}\t{int(p in mer)}\t{int(p in caz)}\n")
rows = []
for og, mem in og_members.items():
    ps = [x for v in mem.values() for x in v]; n = len(ps)
    rows.append((og, len(mem), n, max(len(v) for v in mem.values()), sum(x in sp for x in ps) / n, sum(x in ext for x in ps) / n, sum(x in mer for x in ps) / n, sum(x in caz for x in ps) / n))
with gzip.open(f"{a.out}/og_secretome.tsv.gz", "wt") as g:
    g.write("OG\tn_taxa\tn_proteins\tmax_copies\tfrac_sp\tfrac_extracell\tfrac_merops\tfrac_cazy\n")
    for r in rows: g.write("\t".join(f"{x:.3f}" if isinstance(x, float) else str(x) for x in r) + "\n")
L = [f"proteins in OGs (30 taxa): {len(prot)}; SignalP {len(prot & sp)}; DeepLoc extracellular {len(prot & ext)}; MEROPS {len(prot & mer)}; CAZy {len(prot & caz)}", f"OGs: {len(rows)}"]
for fs in (0.5, 0.8):
    for nt in (8, 10, 15):
        for mx in (3,):
            sel = [r for r in rows if r[4] >= fs and r[1] >= nt and r[3] <= mx]
            tot = sum(r[2] for r in sel)
            L.append(f"secreted OGs frac_sp >= {fs}, taxa >= {nt}, max copies/taxon <= {mx}: {len(sel)} OGs, {tot} proteins, median proteins {sorted(r[2] for r in sel)[len(sel)//2] if sel else 0}")
open(f"{a.out}/summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
