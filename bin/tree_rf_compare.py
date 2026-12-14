#!/usr/bin/env python3
"""Robinson-Foulds distance between two unrooted trees on shared tips.
Usage: tree_rf_compare.py A.nw B.nw [--drop tips.txt]  (run with /usr/bin/python3.12)"""
import sys, argparse
from Bio import Phylo
sys.setrecursionlimit(100000)
def splits(path, keep):
    t = Phylo.read(path, "newick")
    names = sorted(n.name for n in t.get_terminals() if n.name in keep)
    idx = {n: i for i, n in enumerate(names)}
    full = (1 << len(names)) - 1
    out = set()
    def rec(c):
        if c.is_terminal():
            return (1 << idx[c.name]) if c.name in idx else 0
        m = 0
        for ch in c.clades: m |= rec(ch)
        if m and m != full and bin(m).count("1") >= 2 and bin(full ^ m).count("1") >= 2:
            out.add(min(m, full ^ m))
        return m
    rec(t.root)
    return out, set(names)
def tips(path): return {n.name for n in Phylo.read(path, "newick").get_terminals()}
ap = argparse.ArgumentParser(); ap.add_argument("a"); ap.add_argument("b"); ap.add_argument("--drop")
a = ap.parse_args()
shared = tips(a.a) & tips(a.b)
if a.drop: shared -= set(open(a.drop).read().split())
# re-index on identical name list
sa, na = splits(a.a, shared); sb, nb = splits(a.b, shared)
assert na == nb
# splits use the same sorted name order, so bitmasks are comparable
rf = len(sa ^ sb); mx = len(sa) + len(sb)
print(f"shared_tips\t{len(na)}\nsplits_A\t{len(sa)}\nsplits_B\t{len(sb)}\nRF\t{rf}\nRF_normalized\t{rf/mx:.4f}\nshared_splits\t{len(sa & sb)}")
