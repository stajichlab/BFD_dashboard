#!/usr/bin/env python3
"""Per-intron transcript support for the core genomes.
Evidence: Trinity genome-guided transcripts aligned to the genome (GMAP), kept by the annotation pipeline in
Fungi_BFD_runs/genome_annotation_training/<out>/training/transcript.alignments.gff3 (cDNA_match segments).
A transcript junction is the gap between consecutive segments of one transcript (same ID, same strand, gap >= 20 nt).
A coding intron of the final annotation (gap between consecutive CDS features of an mRNA) is SUPPORTED when a transcript
junction has the same sequence, strand, start and end.
Limit: the transcripts were also given to the gene predictor as evidence, so support is agreement with the evidence, not an
independent test. No evidence file means 'no data', never 'unsupported'.
Usage: junction_support.py --map input_map.tsv --genomes <dir with <L>.gff.gz> --families <dir with tier/taxon_map.tsv> --out prefix
"""
import argparse, csv, gzip, os, re, sys
from collections import defaultdict
R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/genome_annotation_training"
ap = argparse.ArgumentParser()
ap.add_argument("--map", required=True); ap.add_argument("--genomes", required=True)
ap.add_argument("--families", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--labels", help="TSV with LOCUSTAG column to restrict to")
a = ap.parse_args()
op = lambda p: gzip.open(p, "rt") if p.endswith(".gz") else open(p)
fam = {}                                   # tier -> set of protein ids
for T in ("B_partial", "C_hog"):
    p = f"{a.families}/{T}/taxon_map.tsv"
    fam[T] = {l.split("\t")[0] for l in open(p)} if os.path.exists(p) else set()
only = {r["LOCUSTAG"] for r in csv.DictReader(open(a.labels), delimiter="\t")} if a.labels else None
rows = []
for r in csv.DictReader(open(a.map), delimiter="\t"):
    L, out = r["LOCUSTAG"], r["out"]
    if only and L not in only: continue
    ev = f"{R}/{out}/training/transcript.alignments.gff3"
    rec = dict(LOCUSTAG=L, out=out, evidence=os.path.exists(ev))
    # final annotation: CDS introns per mRNA
    cds = defaultdict(list); meta = {}
    for line in op(f"{a.genomes}/{L}.gff.gz"):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS": continue
        m = re.search(r"Parent=([^;]+)", f[8])
        if m:
            for par in m.group(1).split(","):
                cds[par].append((int(f[3]), int(f[4]))); meta[par] = (f[0], f[6])
    introns = {}                            # mRNA -> list of (seq, strand, start, end)
    for par, segs in cds.items():
        segs.sort(); seq, st = meta[par]
        introns[par] = [(seq, st, segs[i][1] + 1, segs[i + 1][0] - 1) for i in range(len(segs) - 1) if segs[i + 1][0] - segs[i][1] > 1]
    if not rec["evidence"]:
        rec.update(n_introns=sum(map(len, introns.values())), n_genes_multi=sum(1 for v in introns.values() if v))
        rows.append(rec); print(L, out, "no evidence file", file=sys.stderr); continue
    seg = defaultdict(list)
    for line in op(ev):
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "cDNA_match": continue
        m = re.search(r"ID=([^;]+)", f[8])
        seg[(m.group(1), f[0], f[6])].append((int(f[3]), int(f[4])))
    junc = set()
    for (tid, seq, st), ss in seg.items():
        ss.sort()
        for i in range(len(ss) - 1):
            if ss[i + 1][0] - ss[i][1] - 1 >= 20: junc.add((seq, st, ss[i][1] + 1, ss[i + 1][0] - 1))
    def tally(ids):
        n = sup = g = gfull = 0
        for par in ids:
            v = introns.get(par, [])
            if not v: continue
            k = sum(1 for j in v if j in junc)
            n += len(v); sup += k; g += 1; gfull += (k == len(v))
        return n, sup, g, gfull
    n, s, g, gf = tally(introns)
    rec.update(n_introns=n, supported=s, n_genes_multi=g, genes_all_supported=gf, n_junctions=len(junc))
    for T in fam:
        n, s, g, gf = tally([p for p in fam[T] if p in introns])
        rec.update({f"{T}_introns": n, f"{T}_supported": s, f"{T}_genes": g, f"{T}_genes_all_supported": gf})
    rows.append(rec); print(L, out, rec["n_introns"], rec.get("supported"), file=sys.stderr)
cols = sorted({k for r in rows for k in r}, key=lambda k: (k not in ("LOCUSTAG", "out", "evidence"), k))
with open(a.out + "_per_genome.tsv", "w") as w:
    wr = csv.DictWriter(w, fieldnames=cols, delimiter="\t", restval=""); wr.writeheader(); wr.writerows(rows)
