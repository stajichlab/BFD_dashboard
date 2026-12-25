#!/usr/bin/env python3
"""Check D (CHECKS_DESIGN.md): low complexity (SEG via segmasker) and homorepeats inside IDRs, with a composition-preserving shuffle null.
Usage: 13_lowcomplexity.py DATADIR OUTDIR. SLURM job (multiprocessing); needs `module load singularity` and $SCRATCH."""
import sys, os, gzip, csv, subprocess, zlib
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
D, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
SCR = Path(os.environ["SCRATCH"])
IMG = "/bigdata/stajichlab/shared/singularity_cache/depot.galaxyproject.org-singularity-blast-2.15.0--pl5321h6f7f691_1.img"
PEP = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/input/pep/{}.proteins.fa.gz"
OUTN = {r["LOCUSTAG"]: r["out"] for r in csv.DictReader(open("/bigdata/stajichlab/shared/projects/BFD/BFD_dashboard/docs/training_source/2026-12-07/training_source_by_genome.tsv"), delimiter="\t")}
AA = "ACDEFGHIKLMNPQRSTVWY"; LUT = np.full(256, 20, dtype=np.int8)
for i, a in enumerate(AA): LUT[ord(a)] = i; LUT[ord(a.lower())] = i
HR = "QNSAGPTEDKH"; HRI = [AA.index(a) for a in HR]; MINRUN = 6; NSHUF = 20

def fasta(path):
    name, buf = None, []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line[0] == ">":
                if name: yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else: buf.append(line.strip())
    if name: yield name, "".join(buf)

def runs(c, sid):
    """counts of runs >= MINRUN of each residue in HR, runs not crossing sid boundaries."""
    if c.size == 0: return np.zeros(len(HRI), dtype=np.int64)
    b = np.flatnonzero(np.r_[True, (c[1:] != c[:-1]) | (sid[1:] != sid[:-1])]); ln = np.diff(np.r_[b, c.size]); aa = c[b]
    out = np.zeros(len(HRI), dtype=np.int64)
    for j, a in enumerate(HRI): out[j] = int(((aa == a) & (ln >= MINRUN)).sum())
    return out

def one(args):
    sp, seg = args
    o = OUTN.get(sp); p = PEP.format(o) if o else None
    if not p or not os.path.exists(p): return None
    fa = SCR / f"{sp}.fa"; sg = SCR / f"{sp}.seg"
    with open(fa, "w") as f:
        for n, s in fasta(p): f.write(f">{n}\n{s.rstrip('*')}\n")
    subprocess.run(["singularity", "exec", IMG, "segmasker", "-in", str(fa), "-outfmt", "interval", "-out", str(sg)], check=True, capture_output=True)
    lc = {}; cur = None
    for line in open(sg):
        if line[0] == ">": cur = line[1:].split()[0]; lc[cur] = []
        else: a, _, b = line.split(); lc[cur].append((int(a), int(b)))
    segs = {k: list(zip(g.a.values, g.b.values)) for k, g in seg.groupby("protein_id")}
    idr_codes, idr_sid, ord_codes, ord_sid = [], [], [], []
    n_idr = lc_idr = n_ord = lc_ord = 0; sidc = 0
    for pid, s in fasta(p):
        s = s.rstrip("*"); x = LUT[np.frombuffer(s.encode(), dtype=np.uint8)]
        m = np.zeros(x.size, dtype=bool)
        for a, b in lc.get(pid, []): m[a:b + 1] = True
        if pid in segs:
            for a, b in segs[pid]:
                a0, b0 = max(a - 1, 0), min(b, x.size)
                if b0 <= a0: continue
                idr_codes.append(x[a0:b0]); idr_sid.append(np.full(b0 - a0, sidc, dtype=np.int64)); sidc += 1
                n_idr += b0 - a0; lc_idr += int(m[a0:b0].sum())
        else:
            ord_codes.append(x); ord_sid.append(np.full(x.size, sidc, dtype=np.int64)); sidc += 1; n_ord += x.size; lc_ord += int(m.sum())
    fa.unlink(); sg.unlink()
    ic = np.concatenate(idr_codes) if idr_codes else np.zeros(0, dtype=np.int8); isd = np.concatenate(idr_sid) if idr_sid else np.zeros(0, dtype=np.int64)
    oc = np.concatenate(ord_codes) if ord_codes else np.zeros(0, dtype=np.int8); osd = np.concatenate(ord_sid) if ord_sid else np.zeros(0, dtype=np.int64)
    obs_i = runs(ic, isd); obs_o = runs(oc, osd)
    rng = np.random.default_rng(zlib.crc32(sp.encode())); null = np.array([runs(rng.permutation(ic), isd) for _ in range(NSHUF)])
    row = dict(species_prefix=sp, n_idr_res=n_idr, lc_idr=lc_idr, n_ordprot_res=n_ord, lc_ordprot=lc_ord)
    for j, a in enumerate(HR):
        row[f"obs_idr_{a}"] = int(obs_i[j]); row[f"exp_idr_{a}"] = float(null[:, j].mean()); row[f"sd_idr_{a}"] = float(null[:, j].std())
        row[f"p_idr_{a}"] = float((np.sum(null[:, j] >= obs_i[j]) + 1) / (NSHUF + 1)); row[f"obs_ordprot_{a}"] = int(obs_o[j])
    return row

def main():
    seg = pd.read_parquet(D / "segments_reps.parquet", columns=["species_prefix", "protein_id", "a", "b"])
    jobs = [(sp, g) for sp, g in seg.groupby("species_prefix")]
    print("genomes", len(jobs), flush=True); rows = []
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 8))) as pool:
        for k, r in enumerate(pool.imap_unordered(one, jobs, chunksize=2)):
            if r: rows.append(r)
            if k % 100 == 0: print(k, flush=True)
    pd.DataFrame(rows).to_parquet(O / "lowcomplexity_genome.parquet"); print("done", len(rows), flush=True)
main()
