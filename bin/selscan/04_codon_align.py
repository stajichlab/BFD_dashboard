#!/usr/bin/env python3
"""Phase 1 step 4: protein alignment (MAFFT), back-translation to codons, artefact filters, codeml-ready PHYLIP.

For each orthogroup in --ogs (a list file, one OG per line) using <dir>/og/<OG>.{prot,cds}.fa:
  1. mafft --auto on the protein, back-translate to a codon alignment (N-containing codons become gaps).
  2. column filter 1: drop alignment columns with > MAXGAP (0.5) gap fraction.
  3. segment mask (the Drk1 Coccidioides case): in a sliding window of W=15 alignment columns, a sequence is masked
     (its codons set to gaps) when either
       (a) its best identity to any other sequence in the window is < ID_MIN (0.30; chosen after a test on the Drk1 Coccidioides case and 20 orthogroups, see README), over >= 5 co-aligned residues
           (a gene-model error has no close match; a real divergent clade has relatives that match), or
       (b) it has gaps in > 40% of the window columns where < 10% of the other sequences have gaps (a private gap).
     Windows overlap by 1 column step; a codon masked by any window is masked.
  4. column filter 2: drop columns with > MAXGAP gaps after masking; drop columns containing a stop codon in any sequence.
  5. drop sequences with > 50% gaps; require >= MIN_SEQ sequences and >= MIN_COD codons.
Outputs per OG in <dir>/aln/: <OG>.codon.phy (names s000...), <OG>.names (sXXX -> taxon|protein), and a row in
<dir>/aln_stats/<list name>.tsv: OG, status, n_seq_in/out, columns in/out, codons masked, sequences masked, reason.
"""
import argparse, os, subprocess, sys, tempfile
from collections import Counter

CODON = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                 "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
MAXGAP, W, PRIV_FRAC, MIN_COD = 0.5, 15, 0.4, 150
MIN_SEQ = int(os.environ.get("SEL_MIN_SEQ", "20"))   # phase 1 default 20; the secretome screen uses 10 (multi-copy groups with fewer taxa)
MAFFT_ARGS = os.environ.get("SEL_MAFFT_ARGS", "--auto").split()   # alternative aligner settings, e.g. "--localpair --maxiterate 1000" (L-INS-i)
ID_MIN = float(os.environ.get("SEL_ID_MIN", "0.30"))


def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l[0] == ">": n = l[1:].strip(); d[n] = []
        elif n: d[n].append(l.strip())
    return {k: "".join(v) for k, v in d.items()}


def mafft(prot, tmp):
    fa = f"{tmp}/in.fa"
    with open(fa, "w") as f:
        for k, v in prot.items(): f.write(f">{k}\n{v}\n")
    r = subprocess.run(["mafft"] + MAFFT_ARGS + ["--thread", "1", "--quiet", fa], capture_output=True, text=True)
    if r.returncode: raise RuntimeError(r.stderr[:200])
    d, n = {}, None
    for l in r.stdout.split("\n"):
        if l.startswith(">"): n = l[1:].strip(); d[n] = []
        elif n: d[n].append(l.strip())
    return {k: "".join(v).upper() for k, v in d.items()}


def process(og, base, tmp):
    prot = read_fa(f"{base}/og/{og}.prot.fa"); cds = read_fa(f"{base}/og/{og}.cds.fa")
    names = [n for n in prot if n in cds]
    if len(names) < MIN_SEQ: return dict(OG=og, status="fail", reason=f"only {len(names)} sequences with CDS")
    aln = mafft({n: prot[n] for n in names}, tmp)
    L = len(next(iter(aln.values())))
    cod = {}
    for n in names:
        i, row = 0, []
        for ch in aln[n]:
            if ch == "-": row.append("---")
            else:
                c = cds[n][3 * i: 3 * i + 3].upper(); i += 1
                row.append("---" if (len(c) < 3 or set(c) - set("ACGT")) else c)
        cod[n] = row
    n0 = len(names)
    gf = [sum(cod[n][j] == "---" for n in names) / n0 for j in range(L)]
    keep = [j for j in range(L) if gf[j] <= MAXGAP]
    if len(keep) < MIN_COD: return dict(OG=og, status="fail", reason=f"{len(keep)} columns after gap filter 1")
    aa = {n: [aln[n][j] for j in keep] for n in names}
    cd = {n: [cod[n][j] for j in keep] for n in names}
    K = len(keep)
    import numpy as np
    A = np.array([[ord(ch) for ch in aa[n]] for n in names], dtype=np.int16)      # n x K
    gapm = A == ord("-")
    gapn = gapm.mean(axis=0)
    masked = {n: set() for n in names}
    for i, n in enumerate(names):
        # best-relative identity per window: max over the other sequences of identity over co-aligned residues
        both = ~gapm[i][None, :] & ~gapm                       # n x K, residue in both
        same = (A == A[i][None, :]) & both
        both[i] = False; same[i] = False
        cb = np.concatenate([np.zeros((len(names), 1), int), np.cumsum(both, axis=1)], axis=1)
        cs = np.concatenate([np.zeros((len(names), 1), int), np.cumsum(same, axis=1)], axis=1)
        for s in range(0, max(1, K - W + 1)):
            e = min(K, s + W)
            nb = cb[:, e] - cb[:, s]; ns = cs[:, e] - cs[:, s]
            ok = nb >= 5
            bad = False
            if ok.any() and (ns[ok] / nb[ok]).max() < ID_MIN: bad = True
            cols = np.arange(s, e)
            priv = ((gapm[i][cols]) & (gapn[cols] <= 0.10)).sum()
            if priv / len(cols) > PRIV_FRAC: bad = True
            if bad:
                for j in cols:
                    if not gapm[i][j]: masked[n].add(int(j))
    nmasked = sum(len(v) for v in masked.values()); seq_masked = sum(1 for v in masked.values() if v)
    for n in names:
        for j in masked[n]: cd[n][j] = "---"
    gf2 = [sum(cd[n][j] == "---" for n in names) / n0 for j in range(K)]
    stop = [any(cd[n][j] in ("TAA", "TAG", "TGA") for n in names) for j in range(K)]
    keep2 = [j for j in range(K) if gf2[j] <= MAXGAP and not stop[j]]
    names2 = [n for n in names if sum(cd[n][j] == "---" for j in keep2) / max(1, len(keep2)) <= 0.5]
    if len(names2) < MIN_SEQ: return dict(OG=og, status="fail", reason=f"{len(names2)} sequences after filters", n_seq_in=n0)
    if len(keep2) < MIN_COD: return dict(OG=og, status="fail", reason=f"{len(keep2)} codons after filters", n_seq_in=n0)
    os.makedirs(f"{base}/aln", exist_ok=True)
    with open(f"{base}/aln/{og}.codon.phy", "w") as f:
        f.write(f" {len(names2)} {3 * len(keep2)}\n")
        for i, n in enumerate(names2): f.write(f"s{i:03d}  " + "".join(cd[n][j] for j in keep2) + "\n")
    with open(f"{base}/aln/{og}.names", "w") as f:
        for i, n in enumerate(names2): f.write(f"s{i:03d}\t{n}\t{len(masked[n])}\n")
    return dict(OG=og, status="ok", n_seq_in=n0, n_seq_out=len(names2), cols_aln=L, cols_gap1=K, codons_out=len(keep2),
                codons_masked=nmasked, seqs_masked=seq_masked, reason="")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True); ap.add_argument("--ogs", required=True)
    a = ap.parse_args()
    ogs = [l.strip() for l in open(a.ogs) if l.strip()]
    os.makedirs(f"{a.dir}/aln_stats", exist_ok=True)
    out = f"{a.dir}/aln_stats/{os.path.basename(a.ogs)}.tsv"
    cols = ["OG", "status", "n_seq_in", "n_seq_out", "cols_aln", "cols_gap1", "codons_out", "codons_masked", "seqs_masked", "reason"]
    with open(out, "w") as o, tempfile.TemporaryDirectory(dir=os.environ.get("SCRATCH")) as tmp:
        o.write("\t".join(cols) + "\n")
        for og in ogs:
            try: r = process(og, a.dir, tmp)
            except Exception as e: r = dict(OG=og, status="error", reason=str(e)[:150])
            o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n"); o.flush()
