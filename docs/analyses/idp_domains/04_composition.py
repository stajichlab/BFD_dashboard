#!/usr/bin/env python3
"""Amino-acid composition inside IDR segments, in the rest of the same proteins, and in proteins without an IDR.
Usage: 04_composition.py DATADIR REPO. Reads DATADIR/segments_reps.parquet (genus representatives) and the protein FASTA files.
Output DATADIR/aa_composition.parquet: species_prefix, cls in {idr, ordered_in_idr_protein, ordered_protein}, 20 amino-acid counts.
Run as a SLURM job with many CPUs (multiprocessing over genomes). Run with /usr/bin/python3.12."""
import sys, gzip, csv, os
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
D = Path(sys.argv[1]); REPO = Path(sys.argv[2])
AA = "ACDEFGHIKLMNPQRSTVWY"
LUT = np.full(256, 20, dtype=np.int8)
for i, a in enumerate(AA): LUT[ord(a)] = i; LUT[ord(a.lower())] = i
PEP = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input/pep/{}.proteins.fa.gz"
out_of = {r["LOCUSTAG"]: r["out"] for r in csv.DictReader(open("/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/docs/training_source/2026-12-07/training_source_by_genome.tsv"), delimiter="\t")}

def fasta(path):
    name, buf = None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == ">":
                if name: yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else: buf.append(line.strip())
    if name: yield name, "".join(buf)

def one(args):
    sp, seg = args
    o = out_of.get(sp)
    p = PEP.format(o) if o else None
    if not p or not os.path.exists(p): return sp, None
    segs = {k: list(zip(g.a.values, g.b.values)) for k, g in seg.groupby("protein_id")}
    c = {k: np.zeros(21, dtype=np.int64) for k in ("idr", "ordered_in_idr_protein", "ordered_protein")}
    for pid, s in fasta(p):
        x = LUT[np.frombuffer(s.encode(), dtype=np.uint8)]
        if x.size and x[-1] == 20 and s.endswith("*"): x = x[:-1]
        if pid in segs:
            m = np.zeros(x.size, dtype=bool)
            for a, b in segs[pid]: m[max(a - 1, 0):min(b, x.size)] = True
            c["idr"] += np.bincount(x[m], minlength=21); c["ordered_in_idr_protein"] += np.bincount(x[~m], minlength=21)
        else:
            c["ordered_protein"] += np.bincount(x, minlength=21)
    return sp, c

def main():
    seg = pd.read_parquet(D / "segments_reps.parquet", columns=["species_prefix", "protein_id", "a", "b"])
    jobs = [(sp, g) for sp, g in seg.groupby("species_prefix")]
    print("genomes with segments", len(jobs), flush=True)
    rows, miss = [], []
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 8))) as pool:
        for k, (sp, c) in enumerate(pool.imap_unordered(one, jobs, chunksize=4)):
            if c is None: miss.append(sp); continue
            for cls, v in c.items(): rows.append([sp, cls] + v[:20].tolist())
            if k % 200 == 0: print(k, flush=True)
    pd.DataFrame(rows, columns=["species_prefix", "cls"] + list(AA)).to_parquet(D / "aa_composition.parquet", compression="zstd")
    print("done; missing pep:", len(miss), miss[:10], flush=True)

main()
