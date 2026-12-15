#!/usr/bin/env python3
"""Phase 2 gate follow-ups F1-F5 (spec section "Phase 2 gate follow-ups: fixed rules", 2026-12-14). Descriptive; not a gate.
Classifier, CV, nulls and bootstrap copy the gate code (bin/phase2_gate.py), which is not edited. Run with /usr/bin/python3.12."""
import argparse, csv, itertools, json, os, random
import numpy as np, pandas as pd, pyarrow.parquet as pq
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
COMP = str.maketrans("ACGT", "TGCA")
def rc(s): return s.translate(COMP)[::-1]
def dshuf(s, rng):
    succ = {}
    for x, y in zip(s, s[1:]): succ.setdefault(x, []).append(y)
    for _ in range(2000):
        adj = {k: v[:] for k, v in succ.items()}
        for v in adj.values(): rng.shuffle(v)
        cur, out = s[0], [s[0]]
        for _i in range(len(s) - 1):
            if not adj.get(cur): break
            cur = adj[cur].pop(); out.append(cur)
        else: return "".join(out)
    raise RuntimeError("no Euler path found")
def kmer_matrix(seqs, ks):
    m = {"A": 0, "C": 1, "G": 2, "T": 3}
    X = np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(len(seqs), -1)
    lut = np.zeros(256, np.int64)
    for c, v in m.items(): lut[ord(c)] = v
    C = lut[X]; L = C.shape[1]; feats = []
    for k in ks:
        code = np.zeros((C.shape[0], L - k + 1), np.int64)
        for j in range(k): code = code * 4 + C[:, j:L - k + 1 + j]
        cnt = np.zeros((C.shape[0], 4 ** k), np.float32)
        for j in range(code.shape[1]): np.add.at(cnt, (np.arange(C.shape[0]), code[:, j]), 1)
        feats.append(cnt / code.shape[1])
    return np.hstack(feats)
def wauc(y_sorted, w):
    pos = (y_sorted == 1) * w; neg = (y_sorted == 0) * w
    return float((pos * (np.cumsum(neg) - neg)).sum() / (pos.sum() * neg.sum()))
def oof(X, y, grp, nsplit=5):
    s = np.zeros(len(y))
    for tr, te in GroupKFold(min(nsplit, len(set(grp)))).split(X, y, grp):
        clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=300)); clf.fit(X[tr], y[tr]); s[te] = clf.decision_function(X[te])
    return s
class Scored:
    """Out-of-fold scores for real windows (1) and nulls (0) with genus groups, for weighted (bootstrap) AUROC."""
    def __init__(self, y, s, grp):
        self.o = np.argsort(s); self.y = y[self.o]; self.g = grp[self.o]; self.auc0 = roc_auc_score(y, s)
    def auc(self, wmap):  # wmap: genus -> weight
        return wauc(self.y, np.array([wmap.get(x, 0.0) for x in self.g]))
def run_kind(D, meta, null, seed=1, ks=(1, 2, 3, 4), return_X=False):
    rng = random.Random(seed); real = D.seq.tolist()
    nulls = [rc(s) for s in real] if null == "rc" else [dshuf(s, rng) for s in real]
    y = np.r_[np.ones(len(real)), np.zeros(len(nulls))].astype(int)
    gen = np.r_[D.genome.values, D.genome.values]; grp = meta.loc[gen, "GENUS"].values
    X = kmer_matrix(real + nulls, ks); s = oof(X, y, grp)
    r = Scored(y, s, grp); r.gen = gen[r.o]
    return (r, X, y) if return_X else r
def boot_ci(fn, genera, nb, seed=1):
    rng = np.random.default_rng(seed); out = []
    for _ in range(nb):
        c = np.bincount(rng.integers(0, len(genera), len(genera)), minlength=len(genera)).astype(float)
        out.append(fn(dict(zip(genera, c))))
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))
NAMES = ["".join(p) for k in (1, 2, 3, 4) for p in itertools.product("ACGT", repeat=k)]
def topk(X, y):
    clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=300)).fit(X, y); w = clf[-1].coef_[0]
    return [(NAMES[i], round(float(w[i]), 3)) for i in np.argsort(-np.abs(w))[:20]]
def skew(seqs, lo=0, hi=60):
    a = np.frombuffer("".join(s[lo:hi] for s in seqs).encode(), dtype=np.uint8).reshape(len(seqs), -1)
    return ((a == ord("C")).sum(1) + (a == ord("T")).sum(1) - (a == ord("G")).sum(1) - (a == ord("A")).sum(1)) / (hi - lo)

ap = argparse.ArgumentParser()
R = "/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD_runs"
ap.add_argument("--gate-windows", default=f"{R}/analysis/intron_survey/2026-12-11/gate_windows.parquet")
ap.add_argument("--new-windows", required=True); ap.add_argument("--outdir", required=True)
ap.add_argument("--genomes", default="docs/intron_survey/2026-12-08/genomes_AB.tsv")
ap.add_argument("--introns", default=f"{R}/analysis/intron_survey/2026-12-08/cut/introns_AB.parquet")
ap.add_argument("--tierA", default="docs/intron_survey/2026-12-08/tier_A.tsv"); ap.add_argument("--tierB", default="docs/intron_survey/2026-12-08/tier_B_paired.tsv")
ap.add_argument("--boot", type=int, default=1000); ap.add_argument("--max-genomes", type=int, default=0)
ap.add_argument("--only", default="F5,F2,F3,F4,F1")
a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True); only = set(a.only.split(","))
ta = pd.read_csv(a.tierA, sep="\t"); tb = pd.read_csv(a.tierB, sep="\t")
meta = pd.concat([ta[["LOCUSTAG", "PHYLUM", "GENUS"]], tb[["LOCUSTAG", "PHYLUM", "GENUS"]]]).drop_duplicates("LOCUSTAG").set_index("LOCUSTAG")
meta["GENUS"] = meta["GENUS"].fillna(pd.Series("NOGENUS_" + meta.index.to_series(), index=meta.index))
OK = "[ACGT]{60}"
GW = pq.read_table(a.gate_windows).to_pandas(); GW = GW[GW.seq.str.fullmatch(OK) & GW.genome.isin(meta.index)]
okg = GW.groupby("genome").kind.nunique(); GW = GW[GW.genome.isin(okg[okg == 2].index)]
NW = pq.read_table(a.new_windows).to_pandas(); NW = NW[NW.seq.str.fullmatch(OK) & NW.genome.isin(meta.index)]
if a.max_genomes:
    keep = sorted(GW.genome.unique())[:a.max_genomes]; GW = GW[GW.genome.isin(keep)]; NW = NW[NW.genome.isin(keep)]
GW = GW.reset_index(drop=True); NW = NW.reset_index(drop=True)
INT = GW[GW.kind == "intron"].reset_index(drop=True); CDS = GW[GW.kind == "cds"].reset_index(drop=True)
res = {"n_genomes_gate": int(GW.genome.nunique()), "boot": a.boot}
def save(): json.dump(res, open(os.path.join(a.outdir, "gate_followup_result.json"), "w"), indent=1)

if "F5" in only:
    import duckdb
    G = pd.read_csv(a.genomes, sep="\t"); miss = sorted(set(G.LOCUSTAG) - set(GW.genome))
    con = duckdb.connect()
    rows = []
    for g in miss:
        n = con.execute(f"select count(*) from read_parquet('{a.introns}') where genome=? and len>=132", [g]).fetchone()[0]
        n_all = con.execute(f"select count(*) from read_parquet('{a.introns}') where genome=?", [g]).fetchone()[0]
        rows.append(dict(genome=g, introns_len_ge_132=n, introns_all=n_all, phylum=meta.PHYLUM.get(g), reason="fewer than 20 introns of len>=132" if n < 20 else "OTHER (not explained by the 20-intron rule)"))
    pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "F5_dropped_genomes.tsv"), sep="\t", index=False)
    res["F5"] = dict(n_dropped=len(miss), by_reason=pd.DataFrame(rows).reason.value_counts().to_dict() if rows else {}); save(); print("F5", res["F5"], flush=True)

if "F2" in only:
    out = {}
    for name, D in (("intron", INT), ("cds", CDS)):
        S = skew(D.seq.tolist()); y = np.r_[np.ones(len(S)), np.zeros(len(S))].astype(int)
        auc_S = roc_auc_score(y, np.r_[S, -S])
        r1 = run_kind(D, meta, "rc", ks=(1,)); blocks = [float(skew(D.seq.tolist(), 10 * i, 10 * i + 10).mean()) for i in range(6)]
        expl = (auc_S - 0.5) / (r1.auc0 - 0.5) if r1.auc0 > 0.5 else None
        same = all(b > 0 for b in blocks) or all(b < 0 for b in blocks)
        ratio = max(abs(b) for b in blocks) / max(min(abs(b) for b in blocks), 1e-12)
        verdict = "uniform composition skew" if (expl is not None and expl >= 0.9 and same and ratio < 2) else ("localized" if (not same or ratio >= 2) else "mixed")
        out[name] = dict(auc_S_alone=auc_S, auc_k1_model=r1.auc0, share_of_k1_excess_explained_by_S=expl, block_means_S=blocks, same_sign=same, max_min_ratio=ratio, verdict=verdict, mean_S=float(S.mean()))
        print("F2", name, out[name], flush=True)
    res["F2"] = out; save()

if "F3" in only:
    pool = pd.read_csv(os.path.join(os.path.dirname(a.gate_windows), "gate_phylum_auc.tsv"), sep="\t") if os.path.exists(os.path.join(os.path.dirname(a.gate_windows), "gate_phylum_auc.tsv")) else None
    rows = []
    for ph in ("Microsporidia", "Glomeromycota", "Mucoromycota", "Ascomycota"):
        gset = set(meta.index[meta.PHYLUM == ph]); D = INT[INT.genome.isin(gset)].reset_index(drop=True)
        if len(D) == 0: rows.append(dict(phylum=ph, genomes=0)); continue
        ng = D.genome.nunique(); gen = meta.loc[D.genome, "GENUS"].nunique(); S = skew(D.seq.tolist())
        gc = np.mean([(s.count("G") + s.count("C")) / 60 for s in D.seq])
        per_g = pd.Series(S).groupby(D.genome.values).mean()
        row = dict(phylum=ph, genomes=int(ng), genera=int(gen), windows=int(len(D)), mean_GC=float(gc), mean_S=float(S.mean()), share_genomes_S_gt0=float((per_g > 0).mean()))
        if gen >= 5:
            r = run_kind(D, meta, "rc"); genera = np.array(sorted(set(r.g)))
            lo, hi = boot_ci(lambda w: r.auc(w), genera, a.boot)
            row.update(within_auc=r.auc0, within_lo=lo, within_hi=hi, conclusive=True)
        else: row.update(conclusive=False)
        rows.append(row); print("F3", row, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "F3_phylum_within.tsv"), sep="\t", index=False); res["F3"] = rows; save()

if "F4" in only:
    out = {}
    for null in ("rc", "dshuf"):
        base = run_kind(INT, meta, null); genera0 = np.array(sorted(set(base.g)))
        for kind in ("w5", "w3"):
            D = NW[NW.kind == kind].reset_index(drop=True)
            if len(D) == 0: continue
            r, X, y = run_kind(D, meta, null, return_X=True); genera = np.array(sorted(set(r.g) & set(base.g)))
            diff = lambda w, r=r: r.auc(w) - base.auc(w)
            lo, hi = boot_ci(diff, genera, a.boot)
            out[f"{kind}_{null}"] = dict(auc=r.auc0, auc_interior=base.auc0, diff=r.auc0 - base.auc0, diff_ci=[lo, hi], top20=topk(X, y), n=int(len(D)))
            print("F4", kind, null, out[f"{kind}_{null}"]["auc"], base.auc0, flush=True)
    res["F4"] = out; save()

if "F1" in only:
    I = NW[NW.kind == "inter"].reset_index(drop=True)
    out = {"n_inter": int(len(I)), "n_genomes": int(I.genome.nunique())}
    if len(I):
        gs = set(I.genome); Ii = INT[INT.genome.isin(gs)].reset_index(drop=True); Ci = CDS[CDS.genome.isin(gs)].reset_index(drop=True)
        for null in ("rc", "dshuf"):
            ri = run_kind(Ii, meta, null); rc_ = run_kind(Ci, meta, null); rg = run_kind(I, meta, null)
            genera = np.array(sorted(set(ri.g) & set(rg.g)))
            lo, hi = boot_ci(lambda w: ri.auc(w) - rg.auc(w), genera, a.boot)
            out[null] = dict(auc_intron=ri.auc0, auc_cds=rc_.auc0, auc_intergenic=rg.auc0, margin_intron_minus_intergenic=ri.auc0 - rg.auc0, margin_ci=[lo, hi])
            print("F1", null, out[null], flush=True)
    res["F1"] = out; save()
print("done")
