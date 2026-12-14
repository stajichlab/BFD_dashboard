#!/usr/bin/env python3
"""Per-tip occupancy of a concatenated alignment: non-gap fraction of columns.
Usage: tree_occupancy.py concat.fa [out.tsv]   (reads .gz too)"""
import sys, gzip
def op(p): return gzip.open(p, "rt") if p.endswith(".gz") else open(p)
def main():
    out = open(sys.argv[2], "w") if len(sys.argv) > 2 else sys.stdout
    out.write("tip\tlength\tnon_gap\toccupancy\n")
    name, n, tot = None, 0, 0
    def flush():
        if name: out.write(f"{name}\t{tot}\t{n}\t{n/tot:.4f}\n")
    with op(sys.argv[1]) as fh:
        for line in fh:
            if line[0] == ">":
                flush(); name = line[1:].split()[0]; n = 0; tot = 0
            else:
                s = line.strip(); tot += len(s); n += len(s) - s.count("-") - s.count("X") - s.count("?")
    flush()
main()
