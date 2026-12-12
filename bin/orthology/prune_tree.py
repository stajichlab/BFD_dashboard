#!/usr/bin/env python3
"""Prune the candidate BFD tree (outgroup-rooted) to the core genomes. Compare it with the OrthoFinder species tree
(unrooted Robinson-Foulds on shared tips). Writes <out>.nwk (pruned, rooted as in the candidate tree) and a report.
Usage: prune_tree.py --core core_set.tsv --tree <candidate nwk> --of-tree <SpeciesTree_rooted.txt> --out <prefix>"""
import argparse, csv
from collections import Counter
from Bio import Phylo
ap = argparse.ArgumentParser()
ap.add_argument("--core", required=True); ap.add_argument("--tree", required=True)
ap.add_argument("--of-tree", required=True); ap.add_argument("--out", required=True)
a = ap.parse_args()
rows = list(csv.DictReader(open(a.core), delimiter="\t")); keep = {r["LOCUSTAG"] for r in rows}
ph = {r["LOCUSTAG"]: r["PHYLUM"] for r in rows}
t = Phylo.read(a.tree, "newick")
for tip in [x for x in t.get_terminals() if x.name not in keep]:
    t.prune(tip)
Phylo.write(t, a.out + ".nwk", "newick")
def splits(tree):
    allt = frozenset(x.name for x in tree.get_terminals()); out = set()
    for c in tree.get_nonterminals():
        s = frozenset(x.name for x in c.get_terminals())
        if 1 < len(s) < len(allt) - 1:
            out.add(min(s, allt - s, key=lambda z: (len(z), sorted(z))))
    return out
o = Phylo.read(a.of_tree, "newick")
sa, sb = splits(t), splits(o)
rf = len(sa ^ sb); mx = len(sa) + len(sb)
def rootsplit(tree):
    r = tree.root
    return [dict(Counter(ph[x.name] for x in c.get_terminals())) for c in r.clades]
with open(a.out + "_compare.txt", "w") as w:
    w.write(f"tips: pruned candidate {len(t.get_terminals())}, OrthoFinder {len(o.get_terminals())}\n")
    w.write(f"unrooted bipartitions: candidate {len(sa)}, OrthoFinder {len(sb)}, shared {len(sa & sb)}\n")
    w.write(f"Robinson-Foulds distance {rf} of maximum {mx} (normalised {rf / mx:.3f})\n")
    w.write("root of pruned candidate tree, children:\n")
    for d in rootsplit(t): w.write(f"  {d}\n")
    w.write("root of OrthoFinder tree, children:\n")
    for d in rootsplit(o): w.write(f"  {d}\n")
print(open(a.out + "_compare.txt").read())
