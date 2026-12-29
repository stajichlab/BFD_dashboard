#!/usr/bin/env python3
"""Check B (CHECKS_DESIGN.md): introns relative to IDRs, with a position-matched null. Usage: 10_introns_idr.py DATADIR OUTDIR. SLURM job (multiprocessing)."""
import sys, os, zlib
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
D, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
R = 200; M = 1 << 17

def one(args):
    sp, it, sg = args
    rng = np.random.default_rng(zlib.crc32(sp.encode()))
    codes = {p: i for i, p in enumerate(it.protein_id.unique())}
    pidx = it.protein_id.map(codes).values.astype(np.int64); pos = it.pos.values.astype(np.int64); ln = it.length.values.astype(np.int64)
    sg = sg[sg.protein_id.isin(codes)]
    if len(sg) == 0: return None
    si = sg.protein_id.map(codes).values.astype(np.int64)
    st = si * M + sg.a.values; en = si * M + sg.b.values; o = np.argsort(st); st, en = st[o], en[o]
    def member(p):
        k = pidx * M + p; i = np.searchsorted(st, k, side="right") - 1
        return (i >= 0) & (k <= en[np.maximum(i, 0)])
    inn = member(pos); obs = inn.mean(); n = len(pos)
    rel = pos / ln; lb = it.lbin.values
    res = {}
    for name in ("matched", "uniform"):
        fr = np.empty(R)
        for r in range(R):
            if name == "matched":
                newp = np.empty(n, dtype=np.int64)
                for b in np.unique(lb):
                    m = lb == b; newp[m] = np.clip(np.ceil(rng.choice(rel[m], size=m.sum()) * ln[m]).astype(np.int64), 1, ln[m])
            else:
                newp = rng.integers(1, ln + 1)
            fr[r] = member(newp).mean()
        mu, sd = fr.mean(), fr.std(); p = (np.sum(np.abs(fr - mu) >= abs(obs - mu)) + 1) / (R + 1)
        res[name] = (mu, sd, obs / mu if mu > 0 else np.nan, p)
    ph = it.phase.values
    row = dict(species_prefix=sp, n_introns=n, obs_in_idr=obs, **{f"{k}_{s}": v for k, vs in res.items() for s, v in zip(("null_mean", "null_sd", "OE", "p"), vs)})
    for q in (0, 1, 2):
        row[f"phase{q}_in"] = (ph[inn] == q).mean() if inn.any() else np.nan; row[f"phase{q}_out"] = (ph[~inn] == q).mean() if (~inn).any() else np.nan
    return row

def main():
    it = pd.read_parquet(D / "introns_reps.parquet"); sg = pd.read_parquet(D / "segments_reps.parquet", columns=["species_prefix", "protein_id", "a", "b"])
    itg = dict(list(it.groupby("species_prefix"))); sgg = dict(list(sg.groupby("species_prefix")))
    jobs = [(sp, d, sgg[sp]) for sp, d in itg.items() if sp in sgg and len(d) >= 200]
    print("genomes", len(jobs), flush=True); rows = []
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 8))) as pool:
        for k, r in enumerate(pool.imap_unordered(one, jobs, chunksize=2)):
            if r: rows.append(r)
            if k % 200 == 0: print(k, flush=True)
    pd.DataFrame(rows).to_parquet(O / "introns_idr_genome.parquet"); print("done", len(rows), flush=True)
main()
