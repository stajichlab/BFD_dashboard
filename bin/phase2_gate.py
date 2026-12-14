#!/usr/bin/env python3
"""Phase 2 gate: k-mer classifier on masked 60-nt windows vs reverse-complement and dinucleotide-shuffle nulls,
with a negative control (CDS windows). Rules are fixed in the spec section "Phase 2 gate: fixed values"
(commit e6a816c). Input: gate_windows.py output. Run with /usr/bin/python3.12."""
import argparse, csv, itertools, json, os, random
import numpy as np, pandas as pd, pyarrow.parquet as pq
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupKFold

COMP = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(COMP)[::-1]
def dshuf(s, rng):
    """Dinucleotide-preserving shuffle: random successor lists, accept only if the walk uses every edge.
    First and last base are kept."""
    succ = {}
    for x, y in zip(s, s[1:]): succ.setdefault(x, []).append(y)
    for _ in range(2000):
        adj = {k: v[:] for k, v in succ.items()}
        for v in adj.values(): rng.shuffle(v)
        cur, out = s[0], [s[0]]
        for _i in range(len(s) - 1):
            if not adj.get(cur): break
            cur = adj[cur].pop(); out.append(cur)
        else:
            return "".join(out)
    raise RuntimeError("no Euler path found")

def kmer_matrix(seqs, ks):
    m = {"A": 0, "C": 1, "G": 2, "T": 3}
    X = np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(len(seqs), -1)
    lut = np.zeros(256, np.int64); 
    for c, v in m.items(): lut[ord(c)] = v
    C = lut[X]; L = C.shape[1]; feats = []
    for k in ks:
        code = np.zeros((C.shape[0], L - k + 1), np.int64)
        for j in range(k): code = code * 4 + C[:, j:L - k + 1 + j]
        cnt = np.zeros((C.shape[0], 4 ** k), np.float32)
        for j in range(code.shape[1]): np.add.at(cnt, (np.arange(C.shape[0]), code[:, j]), 1)
        feats.append(cnt / code.shape[1])
    return np.hstack(feats)

def wauc(order_y, w):
    """Weighted AUROC. order_y: labels in score order (ascending); w: weights in the same order. Ties ignored (continuous scores)."""
    pos = (order_y == 1) * w; neg = (order_y == 0) * w
    cneg = np.cumsum(neg) - neg
    return float((pos * cneg).sum() / (pos.sum() * neg.sum()))

def oof_scores(X, y, groups, ks_idx=None, seed=1):
    s = np.zeros(len(y))
    for tr, te in GroupKFold(5).split(X, y, groups):
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=300))
        Xtr = X[tr] if ks_idx is None else X[tr][:, ks_idx]; Xte = X[te] if ks_idx is None else X[te][:, ks_idx]
        clf.fit(Xtr, y[tr]); s[te] = clf.decision_function(Xte)
    return s

ap = argparse.ArgumentParser()
ap.add_argument("--windows", required=True); ap.add_argument("--outdir", required=True)
ap.add_argument("--tierA", default="docs/intron_survey/2026-12-08/tier_A.tsv")
ap.add_argument("--tierB", default="docs/intron_survey/2026-12-08/tier_B_paired.tsv")
ap.add_argument("--boot", type=int, default=1000); ap.add_argument("--max-genomes", type=int, default=0)
a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
W = pq.read_table(a.windows).to_pandas()
ta = pd.read_csv(a.tierA, sep="\t"); tb = pd.read_csv(a.tierB, sep="\t")
meta = pd.concat([ta[["LOCUSTAG", "PHYLUM", "GENUS"]], tb[["LOCUSTAG", "PHYLUM", "GENUS"]]]).drop_duplicates("LOCUSTAG").set_index("LOCUSTAG")
meta["GENUS"] = meta["GENUS"].fillna(pd.Series("NOGENUS_" + meta.index.to_series(), index=meta.index))  # a missing genus becomes its own group
inB = set(tb.LOCUSTAG)
W = W[W.seq.str.fullmatch("[ACGT]{60}")]
# keep only genomes with both kinds
ok = W.groupby("genome").kind.nunique(); W = W[W.genome.isin(ok[ok == 2].index)]
if a.max_genomes: W = W[W.genome.isin(sorted(W.genome.unique())[:a.max_genomes])]
W = W[W.genome.isin(meta.index)].reset_index(drop=True)
rng = random.Random(1)
res, scores = {}, {}
for kind in ("intron", "cds"):
    D = W[W.kind == kind].reset_index(drop=True)
    real = D.seq.tolist()
    for null in ("rc", "dshuf"):
        nulls = [rc(s) for s in real] if null == "rc" else [dshuf(s, rng) for s in real]
        seqs = real + nulls; y = np.r_[np.ones(len(real)), np.zeros(len(nulls))].astype(int)
        gen = np.r_[D.genome.values, D.genome.values]
        grp = meta.loc[gen, "GENUS"].values
        X = kmer_matrix(seqs, (1, 2, 3, 4))
        sc = oof_scores(X, y, grp)
        sc12 = oof_scores(X, y, grp, ks_idx=np.arange(20))
        scores[(kind, null)] = dict(y=y, s=sc, s12=sc12, gen=gen, grp=grp, X=X if kind == "intron" else None)
        print(kind, null, len(D), flush=True)
# AUROC point estimates and genus bootstrap (weights = genus resample counts)
def prep(key, sub=None):
    d = scores[key]; order = np.argsort(d["s"]); g = d["grp"][order]; y = d["y"][order]
    return order, g, y
genera = np.array(sorted(set(scores[("intron", "rc")]["grp"]) & set(scores[("cds", "rc")]["grp"])))
brng = np.random.default_rng(1)
prepd = {k: prep(k) for k in scores}
gi = {gname: i for i, gname in enumerate(genera)}
def weights_for(g, wgen): return np.array([wgen[gi[x]] if x in gi else 0 for x in g], float)
genB = {x for x in genera if any(meta.loc[l, "GENUS"] == x for l in inB if l in meta.index)}
isB_genus = np.array([x in genB for x in genera])
# precompute per-row genus index
rowidx = {k: np.array([gi.get(x, -1) for x in prepd[k][1]]) for k in prepd}
rowB = {k: np.isin(scores[k]["gen"][prepd[k][0]], list(inB)) for k in prepd}
def auc(k, wgen, onlyB=False):
    idx = rowidx[k]; w = np.where(idx >= 0, wgen[np.clip(idx, 0, None)], 0.0)
    if onlyB: w = w * rowB[k]
    return wauc(prepd[k][2], w)
ones = np.ones(len(genera))
point = {f"{k[0]}_{k[1]}": auc(k, ones) for k in scores}
pointB = {f"{k[0]}_{k[1]}": auc(k, ones, True) for k in scores}
boot = {n: [] for n in ["m_rc", "m_dshuf", "b_rc", "b_dshuf"]}
for _ in range(a.boot):
    wg = np.bincount(brng.integers(0, len(genera), len(genera)), minlength=len(genera)).astype(float)
    for n in ("rc", "dshuf"):
        boot["m_" + n].append(auc(("intron", n), wg) - auc(("cds", n), wg))
        boot["b_" + n].append(auc(("intron", n), wg, True) - auc(("intron", n), wg))
q = lambda v: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5)))
gate = {}
for n in ("rc", "dshuf"):
    marg = point[f"intron_{n}"] - point[f"cds_{n}"]; lo, hi = q(boot["m_" + n])
    bd = pointB[f"intron_{n}"] - point[f"intron_{n}"]; blo, bhi = q(boot["b_" + n])
    gate[n] = dict(auc_intron=point[f"intron_{n}"], auc_control=point[f"cds_{n}"], margin=marg, margin_ci=[lo, hi],
                   cond1_pass=bool(marg >= 0.03 and lo > 0), tierB_minus_all=bd, tierB_ci=[blo, bhi], cond2_pass=bool(blo >= -0.03 and bhi <= 0.03))
gate["overall_pass"] = all(gate[n]["cond1_pass"] and gate[n]["cond2_pass"] for n in ("rc", "dshuf"))
# not gated: k=1-2 only, per phylum
extra = {}
for key, d in scores.items():
    from sklearn.metrics import roc_auc_score
    extra[f"{key[0]}_{key[1]}_k12_auc"] = float(roc_auc_score(d["y"], d["s12"]))
ph = []
for n in ("rc", "dshuf"):
    d = scores[("intron", n)]; P = meta.loc[d["gen"], "PHYLUM"].values
    for p in sorted(set(P)):
        m = P == p; ng = len(set(d["gen"][m]))
        ph.append(dict(null=n, phylum=p, genomes=ng, auc=float(roc_auc_score(d["y"][m], d["s"][m])) if len(set(d["y"][m])) == 2 else None, conclusive=ng >= 10))
pd.DataFrame(ph).to_csv(os.path.join(a.outdir, "gate_phylum_auc.tsv"), sep="\t", index=False)
# top k-mers (intron vs rc, intron vs dshuf), fitted on all data
names = ["".join(p) for k in (1, 2, 3, 4) for p in itertools.product("ACGT", repeat=k)]
top = {}
for n in ("rc", "dshuf"):
    d = scores[("intron", n)]; clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=300)).fit(d["X"], d["y"])
    w = clf[-1].coef_[0]; o = np.argsort(-np.abs(w))[:20]; top[n] = [(names[i], float(w[i])) for i in o]
out = dict(n_genomes=int(W.genome.nunique()), n_genera=len(genera), n_windows={k: int((W.kind == k).sum()) for k in ("intron", "cds")},
           point=point, pointB=pointB, gate=gate, extra=extra, top_kmers=top, boot=a.boot)
json.dump(out, open(os.path.join(a.outdir, "gate_result.json"), "w"), indent=1)
print(json.dumps(dict(gate=gate, extra=extra), indent=1))
