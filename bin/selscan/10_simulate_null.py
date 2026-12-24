#!/usr/bin/env python3
"""Phase 1 step 10: null simulations for calibration (PAML evolver, codon model with site classes, NO positive selection).
For each real gene in --ogs, one replicate is simulated with:
  tree      : the branch lengths estimated for that gene in stage 1 (M0), from <real>/codeml_out/<OG>.out.txt.gz
  kappa     : the M0 estimate for that gene
  omega     : the 10 site classes of the gene's fitted M7 (beta) distribution (class probabilities 0.1; all omegas < 1).
              This evolver (4.10.10) reads only the one-omega format, so each class is simulated separately (same tree, kappa, frequencies)
              and every site takes its codon from the class drawn for it (equal probabilities).
  codon freq: F3x4 from the nucleotide composition per codon position of the real alignment
  length    : same number of codons and the same taxa
  gaps      : the real alignment's gap and mask pattern is copied onto the simulated alignment (same taxa, same positions)
The simulated alignments are written as <out>/aln/<OG>.codon.phy (+ .names) so that 06_codeml_sites.py runs on them unchanged.
Because M7 is true by construction, any M7-vs-M8 significance is a false positive of the pipeline.
Usage: 10_simulate_null.py --real <ony30 dir> --out <dir> --ogs <list>
"""
import argparse, gzip, os, re, shutil, subprocess, tempfile
from collections import Counter

ap = argparse.ArgumentParser()
ap.add_argument("--real", required=True); ap.add_argument("--out", required=True); ap.add_argument("--ogs", required=True)
a = ap.parse_args(); os.makedirs(f"{a.out}/aln", exist_ok=True)
NT = "TCAG"
CODONS = [x + y + z for x in NT for y in NT for z in NT]
STOP = {"TAA", "TAG", "TGA"}
log = open(f"{a.out}/sim_log.tsv", "a")
for k, og in enumerate([l.strip() for l in open(a.ogs) if l.strip()]):
    try:
        txt = gzip.open(f"{a.real}/codeml_out/{og}.out.txt.gz", "rt").read()
        m = re.search(r"tree length =\s+[\d.]+\n\n(?:\(.*\);\n\n)?(\(.*s\d{3}:.*\);)", txt)
        tree = re.sub(r"s(\d{3})", lambda x: str(int(x.group(1)) + 1), m.group(1))
        kappa = float(re.search(r"kappa \(ts/tv\) =\s+([\d.]+)", txt).group(1))
        m7 = re.split(r"\nNSsites Model 7:", txt)[1].split("NSsites Model 8:")[0]
        pm = re.search(r"\np:\s+([\d. ]+)\nw:\s+([\d. ]+)", m7)
        pr, w = pm.group(1).split(), pm.group(2).split()
        L = open(f"{a.real}/aln/{og}.codon.phy").read().split("\n")
        n, nt = map(int, L[0].split()); nc = nt // 3
        seq = {}
        for x in L[1:]:
            if x.strip(): s, q = x.split(None, 1); seq[s] = q.strip()
        names = list(seq)
        pos = [Counter() for _ in range(3)]
        for s in names:
            for j in range(nc):
                c = seq[s][3 * j:3 * j + 3]
                if c != "---" and c not in STOP:
                    for p in range(3): pos[p][c[p]] += 1
        f = [{b: (pos[p][b] + 1) / (sum(pos[p].values()) + 4) for b in NT} for p in range(3)]
        fr = [0.0 if c in STOP else f[0][c[0]] * f[1][c[1]] * f[2][c[2]] for c in CODONS]
        tot = sum(fr); fr = [x / tot for x in fr]
        import random
        rng = random.Random(1000 + k)
        cls = [rng.randrange(len(pr)) for _ in range(nc)]          # class of each site (probabilities are all 0.1)
        sims = []
        with tempfile.TemporaryDirectory(dir=os.environ.get("SCRATCH")) as tmp:
            for ci, wk in enumerate(w):
                ctl = f"0\n{2 * (k * 20 + ci) + 100003}\n{n} {nc} 1\n-1\n\n{tree}\n\n{max(float(wk), 1e-6)}\n{kappa}\n\n"
                ctl += "\n".join(" ".join(f"{x:.8f}" for x in fr[i:i + 4]) for i in range(0, 64, 4)) + "\n\n0\n"
                open(f"{tmp}/MCcodon.dat", "w").write(ctl)
                r = subprocess.run(["evolver", "6", "MCcodon.dat"], cwd=tmp, capture_output=True, text=True, timeout=600)
                if not os.path.exists(f"{tmp}/mc.txt"):
                    open(f"{a.out}/last_ctl.txt", "w").write(ctl); open(f"{a.out}/last_stdout.txt", "w").write(r.stdout + r.stderr)
                    raise RuntimeError("no mc.txt")
                if ci == 0: open(f"{a.out}/mc_head.txt", "w").write("".join(open(f"{tmp}/mc.txt").readlines()[:6])[:600])
                d = {}
                for l in open(f"{tmp}/mc.txt"):
                    q = re.match(r"S(\d+)\s+(.+)", l)
                    if q: d[int(q.group(1)) - 1] = q.group(2).replace(" ", "")
                sims.append(d)
        sim = {i: "".join(sims[cls[j]][i][3 * j:3 * j + 3] for j in range(nc)) for i in range(n)}
        if len(sim) != n or any(len(v) != nt for v in sim.values()): raise RuntimeError(f"unexpected sim shape {len(sim)} {[len(v) for v in sim.values()][:3]} vs {n} {nt}")
        with open(f"{a.out}/aln/{og}.codon.phy", "w") as g:
            g.write(f" {n} {nt}\n")
            for i, s in enumerate(names):
                real, sm = seq[s], sim[i]
                out = "".join("---" if real[3 * j:3 * j + 3] == "---" else sm[3 * j:3 * j + 3] for j in range(nc))
                g.write(f"{s}  {out}\n")
        shutil.copy(f"{a.real}/aln/{og}.names", f"{a.out}/aln/{og}.names")
        log.write(f"{og}\tok\t{n}\t{nc}\t{kappa}\t{'|'.join(w)}\n")
    except Exception as e:
        log.write(f"{og}\tfail\t{str(e)[:150]}\n")
    log.flush()
