#!/usr/bin/env python3
"""Check A (CHECKS_DESIGN.md): gene-model artifact audit. Usage: 09_audit.py DATADIR OUTDIR. Run with /usr/bin/python3.12."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
D, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
gi = pd.read_parquet(D / "genome_idr.parquet", columns=["species_prefix", "PHYLUM", "CLASS"])
pf = pd.read_parquet(D / "prot_flags.parquet").merge(gi, on="species_prefix")
print("proteins", len(pf), pf.model.value_counts(dropna=False).to_dict(), flush=True)
MIN = 30
def wdiff(df, flag, a, b, col):
    """weighted over length bins: rate(col | flag==a) - rate(col | flag==b)."""
    t = df.groupby(["species_prefix", "lbin", flag])[col].agg(["mean", "size"]).unstack(flag)
    ok = (t["size"][a].fillna(0) >= MIN) & (t["size"][b].fillna(0) >= MIN)
    t = t[ok]
    if t.empty: return pd.DataFrame(columns=["species_prefix", "diff", "ratio", "n_bins"])
    w = np.minimum(t["size"][a], t["size"][b]); da = t["mean"][a]; db = t["mean"][b]
    r = pd.DataFrame({"w": w, "d": (da - db) * w, "a": da * w, "b": db * w}).groupby("species_prefix").sum()
    r["diff"] = r.d / r.w; r["ratio"] = r.a / r.b.replace(0, np.nan); r["n_bins"] = t.groupby("species_prefix").size()
    return r.reset_index()[["species_prefix", "diff", "ratio", "n_bins"]]
res = []
sub = pf[pf.model.isin(["complete", "incomplete"])]
for col, name in (("nterm_idr", "N-terminal IDR"), ("cterm_idr", "C-terminal IDR")):
    r = wdiff(sub, "model", "incomplete", "complete", col).merge(gi, on="species_prefix"); r["check"] = "A1 " + name; res.append(r)
pf["signal"] = pf.has_sp | pf.has_mt
pf["sig"] = np.where(pf.signal, "with", "without")
for col, name in (("nterm_idr", "N-terminal IDR"), ("cterm_idr", "C-terminal IDR")):
    r = wdiff(pf, "sig", "with", "without", col).merge(gi, on="species_prefix"); r["check"] = "A2 signal vs none, " + name; res.append(r)
R = pd.concat(res); R.to_csv(O / "audit_genome_level.tsv.gz", sep="\t", index=False, float_format="%.5f")
cl = gi.CLASS.value_counts(); cl = cl[cl >= 8].index
rows = []
for chk, d in R.groupby("check"):
    for lvl in ("CLASS", "PHYLUM"):
        for k, g in d.groupby(lvl):
            if lvl == "CLASS" and k not in cl: continue
            if len(g) < 3: continue
            rows.append(dict(check=chk, level=lvl, group=k, n_genomes=len(g), median_diff=g["diff"].median(), median_ratio=g.ratio.median(),
                             share_positive=(g["diff"] > 0).mean()))
S = pd.DataFrame(rows); S.to_csv(O / "audit_summary.tsv", sep="\t", index=False, float_format="%.4f")
tot = {}
for chk, d in R.groupby("check"): tot[chk] = dict(n_genomes=len(d), median_diff=d["diff"].median(), median_ratio=d.ratio.median())
pd.DataFrame(tot).T.to_csv(O / "audit_overall.tsv", sep="\t", float_format="%.4f")
cnt = pf.groupby("model").agg(proteins=("f", "size"), genomes=("species_prefix", "nunique"), nterm=("nterm_idr", "mean"), cterm=("cterm_idr", "mean"))
cnt.to_csv(O / "audit_model_counts.tsv", sep="\t", float_format="%.4f")
print(pd.DataFrame(tot).T.round(4).to_string()); print(cnt.round(4).to_string())
cls = S[(S.level == "CLASS")]
for chk, d in cls.groupby("check"): print(chk, "classes", len(d), "max |median diff|", d.median_diff.abs().max().round(4), "classes with |diff|>=0.03:", int((d.median_diff.abs() >= 0.03).sum()))
