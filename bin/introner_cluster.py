#!/usr/bin/env python3
"""Within-genome introner survey (Phase 1/3, reframed Q6): cluster introns of each genome with cd-hit-est.
Input : introns_<name>.parquet from cut_introns.py. Needs `module load cd-hit/4.8.1` (cd-hit-est on PATH).
Per genome: introns of length 40..1500 are clustered (identity >= --id, word size 5, alignment coverage of the
shorter sequence >= 0.8). A candidate introner family = a cluster with >= --min-members introns from >= --min-genes
distinct transcripts. The input has no gene-homology information, so paralogous genes can make a cluster:
the output is "candidate introner family", not a transfer or a mobile-element claim.
Output: introner_<name>_clusters.tsv (genome, cluster, n_members, n_transcripts, mean_len, rep_intron_id) and
        introner_<name>_summary.tsv (genome, n_introns, n_clustered_families, n_introns_in_families, frac_in_families).
Run with /usr/bin/python3.12.
"""
import argparse, os, subprocess, tempfile
import pyarrow.parquet as pq
ap = argparse.ArgumentParser(); ap.add_argument("--introns", required=True); ap.add_argument("--name", required=True)
ap.add_argument("--outdir", required=True); ap.add_argument("--id", type=float, default=0.85)
ap.add_argument("--min-members", type=int, default=5); ap.add_argument("--min-genes", type=int, default=3)
ap.add_argument("--genomes", default=""); ap.add_argument("--max-per-genome", type=int, default=0)
ap.add_argument("--shuffle", action="store_true", help="null: dinucleotide-shuffle every intron (seed 1) before clustering")
ap.add_argument("--threads", type=int, default=1); ap.add_argument("--tmp", default=os.environ.get("SCRATCH", "/tmp"))
a = ap.parse_args()
if a.shuffle:
    import random, sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    _ns = {}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "phase2_gate.py")).read().split("ap = argparse")[0], _ns)
    _rng = random.Random(1)
KEEP = {l.split("\t")[0] for l in open(a.genomes).read().splitlines()[1:]} if a.genomes else None
by = {}
pf = pq.ParquetFile(a.introns)
for rg in range(pf.num_row_groups):
    t = pf.read_row_group(rg, columns=["genome", "intron_id", "transcript_id", "seq", "len"]).to_pydict()
    for g, i, tr, s, l in zip(t["genome"], t["intron_id"], t["transcript_id"], t["seq"], t["len"]):
        if KEEP is not None and g not in KEEP: continue
        if a.max_per_genome and len(by.get(g, [])) >= a.max_per_genome: continue
        by.setdefault(g, []).append((i, tr, s, l))
mem = open(os.path.join(a.outdir, f"introner_{a.name}_members.tsv"), "w"); mem.write("genome\tcluster\tintron_id\ttranscript_id\n")
cl = open(os.path.join(a.outdir, f"introner_{a.name}_clusters.tsv"), "w"); cl.write("genome\tcluster\tn_members\tn_transcripts\tmean_len\trep_intron_id\n")
sm = open(os.path.join(a.outdir, f"introner_{a.name}_summary.tsv"), "w"); sm.write("genome\tn_introns\tn_families\tn_introns_in_families\tfrac_in_families\n")
for g, L in by.items():
    L = [x for x in L if 40 <= x[3] <= 1500]
    with tempfile.TemporaryDirectory(dir=a.tmp) as d:
        fa = os.path.join(d, "in.fa")
        with open(fa, "w") as f:
            for i, tr, s, l in L: f.write(f">{i}\n{_ns['dshuf'](s, _rng) if a.shuffle and set(s) <= set('ACGT') else s}\n")
        subprocess.run(["cd-hit-est", "-i", fa, "-o", os.path.join(d, "out"), "-c", str(a.id), "-n", "5", "-aS", "0.8",
                        "-d", "0", "-T", str(a.threads), "-M", "4000", "-r", "0"], check=True, stdout=subprocess.DEVNULL)
        tr_of = {i: tr for i, tr, s, l in L}; ln = {i: l for i, tr, s, l in L}
        clusters, cur = [], None
        for line in open(os.path.join(d, "out.clstr")):
            if line.startswith(">Cluster"): cur = []; clusters.append(cur)
            else: cur.append(line.split(">")[1].split("...")[0])
    fam = [c for c in clusters if len(c) >= a.min_members and len({tr_of[i] for i in c}) >= a.min_genes]
    for k, c in enumerate(fam):
        for i in c: mem.write(f"{g}\t{k}\t{i}\t{tr_of[i]}\n")
        cl.write(f"{g}\t{k}\t{len(c)}\t{len({tr_of[i] for i in c})}\t{sum(ln[i] for i in c)/len(c):.1f}\t{c[0]}\n")
    inf = sum(len(c) for c in fam)
    sm.write(f"{g}\t{len(L)}\t{len(fam)}\t{inf}\t{inf/len(L) if L else 0:.4f}\n")
cl.close(); sm.close(); mem.close(); print("done", len(by))
