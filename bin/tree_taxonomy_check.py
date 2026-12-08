#!/usr/bin/env python3
"""Check a BFD tree against the taxonomy in species.parquet (v0 check, spec 2026-12-07).

Tips are LOCUSTAGs. Taxonomy comes from the `species` view of db/BFD.duckdb.
The tree is treated as UNROOTED. A taxon S is monophyletic if some edge splits S from the rest.
For each taxon with >= MIN_TIPS tips (phylum, class) the script finds the clade (or its
complement) with the highest Jaccard index against S, and reports recall (fraction of S inside
the clade) and precision (fraction of the clade that is S), plus the tips outside.
Check 1: phyla monophyletic (named exceptions listed before viewing, not in this script).
Check 2: class recall >= 0.95 (starting value).
Check 3: backbone support summary (only with a *.support.treefile).
Check 4: smallest split holding all Rozellomycota + Aphelidiomycota tips, and what else it holds.
Usage: tree_taxonomy_check.py --tree T --db BFD.duckdb --outdir DIR [--min-tips 5]
Run with /usr/bin/python3.12.
"""
import argparse, csv, os, statistics, sys
import duckdb
from Bio import Phylo


def load(tree_path):
    t = Phylo.read(tree_path, "newick")
    return t


def clade_sets(tree, index):
    """Return list of (bitmask, support) for every internal clade, using a fixed rooting."""
    out = []
    def rec(c):
        if c.is_terminal():
            return 1 << index[c.name]
        m = 0
        for ch in c.clades:
            m |= rec(ch)
        out.append((m, c.confidence))
        return m
    sys.setrecursionlimit(100000)
    full = rec(tree.root)
    return out, full


def popcount(x):
    return bin(x).count("1")


def best_clade(S, clades, full):
    best = None
    ns = popcount(S)
    for m, _ in clades:
        for side in (m, full & ~m):
            inter = popcount(S & side)
            if inter == 0:
                continue
            union = ns + popcount(side) - inter
            j = inter / union
            if best is None or j > best[0]:
                best = (j, side, inter)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", required=True)
    ap.add_argument("--db", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-tips", type=int, default=5)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    tree = load(a.tree)
    tips = [t.name for t in tree.get_terminals()]
    index = {n: i for i, n in enumerate(tips)}
    con = duckdb.connect(a.db, read_only=True)
    tax = {r[0]: r[1:] for r in con.execute(
        'select LOCUSTAG, PHYLUM, "CLASS", GENUS from species').fetchall()}
    missing = [n for n in tips if n not in tax]
    clades, full = clade_sets(tree, index)

    def group(level):
        g = {}
        for n in tips:
            v = tax.get(n, (None, None, None))[level]
            if v and v not in ("None", "NoPhylum"):
                g.setdefault(v, 0)
                g[v] |= 1 << index[n]
        return g

    rows = []
    for level, name in ((0, "phylum"), (1, "class")):
        for tx, S in sorted(group(level).items()):
            ns = popcount(S)
            if ns < a.min_tips:
                continue
            j, side, inter = best_clade(S, clades, full)
            nside = popcount(side)
            outside = [tips[i] for i in range(len(tips)) if (S >> i) & 1 and not (side >> i) & 1]
            intruders = [tips[i] for i in range(len(tips)) if (side >> i) & 1 and not (S >> i) & 1]
            rows.append(dict(level=name, taxon=tx, n_tips=ns, clade_size=nside,
                             recall=round(inter / ns, 4), precision=round(inter / nside, 4),
                             monophyletic=(inter == ns and nside == ns),
                             n_outside=len(outside), n_intruders=len(intruders),
                             outside_tips=",".join(outside[:30]),
                             intruder_phyla=",".join(sorted({str(tax.get(i, ("?",))[0]) for i in intruders})[:10])))
    with open(os.path.join(a.outdir, "taxonomy_check.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)

    # check 4
    root_taxa = {"Rozellomycota", "Aphelidiomycota"}
    S = 0
    for n in tips:
        if tax.get(n, (None,))[0] in root_taxa:
            S |= 1 << index[n]
    c4 = {}
    if S:
        # smallest split (clade or complement) that holds all of S
        cand = []
        for m, _ in clades:
            for side in (m, full & ~m):
                if side & S == S:
                    cand.append(side)
        side = min(cand, key=popcount)
        members = [tips[i] for i in range(len(tips)) if (side >> i) & 1]
        comp = {}
        for n in members:
            p = tax.get(n, ("?",))[0]
            comp[p] = comp.get(p, 0) + 1
        c4 = dict(n_target_tips=popcount(S), smallest_split_size=len(members), composition=comp)
    sup = [c for _, c in clades if c is not None]
    with open(os.path.join(a.outdir, "summary.txt"), "w") as f:
        f.write(f"tree: {a.tree}\ntips: {len(tips)}\ntips not in species: {len(missing)}\n")
        f.write(f"phyla checked: {sum(r['level']=='phylum' for r in rows)}; monophyletic: "
                f"{sum(r['level']=='phylum' and r['monophyletic'] for r in rows)}\n")
        cl = [r for r in rows if r['level'] == 'class']
        f.write(f"classes checked: {len(cl)}; recall>=0.95: {sum(r['recall']>=0.95 for r in cl)}\n")
        f.write(f"check4: {c4}\n")
        if sup:
            f.write(f"internal nodes with support: {len(sup)}; median {statistics.median(sup):.3f}; "
                    f"fraction >=0.9: {sum(s>=0.9 for s in sup)/len(sup):.3f}\n")
        else:
            f.write("no support values in this tree file\n")
    print(open(os.path.join(a.outdir, "summary.txt")).read())


if __name__ == "__main__":
    main()
