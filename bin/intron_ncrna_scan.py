#!/usr/bin/env python3
"""Rfam scan of intron sequences with a shuffled-sequence control (pilot). Run with /usr/bin/python3.12 from the repo root.
Per genome: introns of length >= 80 nt from introns_AB.parquet, at most --n per genome by hash order (as stored). Each intron is also
dinucleotide-shuffled (seed 1) to give a control set of the same length and composition. cmscan (Infernal 1.1.4) is run with the pipeline's
settings (--cut_ga --rfam --nohmmonly, --clanin) against Rfam 14.5 on both sets. A hit is reported from the real set only after
comparison with the control: the control hit rate per Rfam family is the false-positive estimate.
FIXED BEFORE RESULTS (2026-12-11): a family is 'supported' in a genome set when real hits >= 3 and control hits = 0 for that family.
Output: <out>/<tag>.real.tblout, <tag>.ctrl.tblout, <tag>_summary.tsv. Hits are Rfam gathering-threshold hits, not validated RNAs."""
import argparse, os, random, subprocess, sys
import pyarrow.parquet as pq
sys.path.insert(0, os.path.dirname(__file__))
src = open(os.path.join(os.path.dirname(__file__), "phase2_gate.py")).read().split("ap = argparse")[0]
ns = {}; exec(src, ns); dshuf = ns["dshuf"]
ap = argparse.ArgumentParser(); ap.add_argument("--genomes", required=True, help="comma-separated LOCUSTAGs"); ap.add_argument("--n", type=int, default=3000)
ap.add_argument("--tag", required=True); ap.add_argument("--out", required=True); ap.add_argument("--cpu", type=int, default=2)
ap.add_argument("--introns", default="/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs/analysis/intron_survey/2026-12-08/cut/introns_AB.parquet")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
G = set(a.genomes.split(",")); got = {g: [] for g in G}
pf = pq.ParquetFile(a.introns)
for rg in range(pf.num_row_groups):
    t = pf.read_row_group(rg, columns=["genome", "intron_id", "seq", "len"]).to_pydict()
    for g, i, s, L in zip(t["genome"], t["intron_id"], t["seq"], t["len"]):
        if g in G and L >= 80 and len(got[g]) < a.n and set(s) <= set("ACGT"): got[g].append((i, s))
rng = random.Random(1); work = os.environ.get("SCRATCH", "/tmp")
fr, fc = f"{work}/{a.tag}.real.fa", f"{work}/{a.tag}.ctrl.fa"
with open(fr, "w") as r, open(fc, "w") as c:
    for g, L in got.items():
        for i, s in L: r.write(f">{i}\n{s}\n"); c.write(f">{i}\n{dshuf(s, rng)}\n")
nt = sum(len(s) for L in got.values() for _, s in L); print("introns", sum(len(v) for v in got.values()), "nt", nt, flush=True)
RF = "/srv/projects/db/rfam/14.5"
Z = nt * 2 / 1e6  # Mb searched, both strands (cmscan --rfam uses this for E-values; --cut_ga does not depend on it)
for kind, fa in (("real", fr), ("ctrl", fc)):
    subprocess.run(["cmscan", "--cut_ga", "--rfam", "--nohmmonly", "--cpu", str(a.cpu), "--clanin", f"{RF}/Rfam.clanin", "--oclan", "--fmt", "2",
                    "--tblout", f"{a.out}/{a.tag}.{kind}.tblout", "-o", "/dev/null", f"{RF}/Rfam.cm", fa], check=True)
    print("done", kind, flush=True)
