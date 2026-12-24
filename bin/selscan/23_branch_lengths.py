#!/usr/bin/env python3
"""Phase 2 check: branch lengths (M0, codon substitutions per codon) from the stage-1 trees of the phase 1 screen, per branch of interest.
Reads <ony30>/codeml_out/<OG>.out.txt.gz for genes in --n random genes (seeded) that have all 6 Ajellomycetaceae tips; writes the median length of the AJE6 stem,
of each terminal branch (all 30 taxa) and of the internal branches of the AJE6 clade."""
import argparse, csv, gzip, importlib.util, os, random, re, statistics, sys
spec = importlib.util.spec_from_file_location("s06", os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "06_codeml_sites.py"))
s06 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s06)
ap = argparse.ArgumentParser(); ap.add_argument("--ony", required=True); ap.add_argument("--n", type=int, default=400); a = ap.parse_args()
g2l = {r["GENUS"]: r["LOCUSTAG"] for r in csv.DictReader(open(f"{a.ony}/ony30/taxa_codeml.tsv"), delimiter="\t")}; l2g = {v: k for k, v in g2l.items()}
AJE = ["Blastomyces", "Histoplasma", "Emergomyces", "Paracoccidioides", "Helicocarpus", "Emmonsiellopsis"]
ogs = sorted(f[:-11] for f in os.listdir(f"{a.ony}/ony30/codeml_out") if f.endswith(".out.txt.gz")); random.Random(7).shuffle(ogs)
def leaves(n): return {n.name} if not n.ch else set().union(*(leaves(c) for c in n.ch))
stem, term, ajint, tot = [], {}, [], []; used = 0
for og in ogs:
    if used >= a.n: break
    txt = gzip.open(f"{a.ony}/ony30/codeml_out/{og}.out.txt.gz", "rt").read()
    m = re.search(r"tree length =\s+[\d.]+\n\n(?:\(.*\);\n\n)?(\(.*s\d{3}:.*\);)", txt)
    nm = {l.split("\t")[0]: l2g.get(l.split("\t")[1].split("|")[0]) for l in open(f"{a.ony}/ony30/aln/{og}.names")}
    want = {s for s, g in nm.items() if g in AJE}
    if len(want) < 6 or not m: continue
    t = s06.parse(m.group(1).replace(" ", "").rstrip(";"))
    def walk(n):
        if not n.ch: term.setdefault(nm[n.name], []).append(n.bl); return
        if leaves(n) == want: stem.append(n.bl); ajint.extend(c.bl for c in n.ch if c.ch)
        for c in n.ch: walk(c)
    walk(t); used += 1
print("genes used:", used)
print("AJE6 stem: median %.3f (IQR %.3f-%.3f)" % (statistics.median(stem), *statistics.quantiles(stem, n=4)[::2]))
print("internal branches inside AJE6: median %.3f" % statistics.median(ajint))
for g, v in sorted(term.items(), key=lambda x: -statistics.median(x[1])): print("terminal %-18s median %.3f  n=%d" % (g, statistics.median(v), len(v)))
