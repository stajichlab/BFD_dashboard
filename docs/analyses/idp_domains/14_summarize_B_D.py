#!/usr/bin/env python3
"""Summaries for checks B and D, applying the rules in CHECKS_DESIGN.md as written (rules not changed). Usage: 14_summarize_B_D.py DATADIR OUTDIR.
Written 2026-12-20; the B and D result parquet files were made on 2026-12-12 and had not been summarised."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
D, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True)
gi = pd.read_parquet(D / "genome_idr.parquet", columns=["species_prefix", "PHYLUM", "CLASS"]).drop_duplicates("species_prefix")
cl = gi.CLASS.value_counts(); keep = set(cl[cl >= 8].index)
# ---- B
b = pd.read_parquet(D / "introns_idr_genome.parquet").merge(gi, on="species_prefix")
print("B genomes", len(b), "with class in >=8 set", int(b.CLASS.isin(keep).sum()), "introns median", b.n_introns.median())
b["sign_m"] = np.sign(b.matched_OE - 1); b["sign_u"] = np.sign(b.uniform_OE - 1)
rows = []
for k, g in b[b.CLASS.isin(keep)].groupby("CLASS"):
    r = dict(CLASS=k, n_genomes=len(g), median_obs_in_idr=g.obs_in_idr.median(), median_OE_matched=g.matched_OE.median(), median_OE_uniform=g.uniform_OE.median(),
             share_OE_matched_gt1=(g.matched_OE > 1).mean(), share_OE_matched_lt1=(g.matched_OE < 1).mean(), share_p_matched_lt_0_05=(g.matched_p < 0.05).mean(),
             median_phase0_in=g.phase0_in.median(), median_phase0_out=g.phase0_out.median(), median_phase1_in=g.phase1_in.median(), median_phase1_out=g.phase1_out.median(),
             median_phase2_in=g.phase2_in.median(), median_phase2_out=g.phase2_out.median())
    med = r["median_OE_matched"]; sgn = np.sign(med - 1); share = (g.sign_m == sgn).mean() if sgn != 0 else 0
    r["rule_outside_0.90_1.10"] = bool(med < 0.9 or med > 1.1); r["share_genomes_same_sign_as_median"] = share
    r["class_association"] = bool(r["rule_outside_0.90_1.10"] and share >= 0.75); rows.append(r)
S = pd.DataFrame(rows).sort_values("median_OE_matched"); S.to_csv(O / "introns_idr_class_summary.tsv", sep="\t", index=False, float_format="%.4f")
ev = S[S.n_genomes >= 1]
print("B classes", len(S), "with association by rule", int(S.class_association.sum()), "share", round(S.class_association.mean(), 3), "(rule needs >= 0.75)")
print("B pooled median matched OE", round(b.matched_OE.median(), 4), "uniform OE", round(b.uniform_OE.median(), 4), "obs share in IDR", round(b.obs_in_idr.median(), 4))
print("B shares: genomes OE>1:", round((b.matched_OE > 1).mean(), 3), " OE<1:", round((b.matched_OE < 1).mean(), 3))
# ---- D
d = pd.read_parquet(D / "lowcomplexity_genome.parquet").merge(gi, on="species_prefix")
print("D genomes", len(d))
d["lc_share_idr"] = d.lc_idr / d.n_idr_res; d["lc_share_ordprot"] = d.lc_ordprot / d.n_ordprot_res
AA = "QNSAGPTEDKH"; rows = []
for a in AA:
    oe = d[f"obs_idr_{a}"] / d[f"exp_idr_{a}"].replace(0, np.nan); p = d[f"p_idr_{a}"]
    rows.append(dict(residue=a, genomes_with_expected_gt0=int(oe.notna().sum()), median_OE=oe.median(), share_OE_ge_1_5=(oe >= 1.5).mean(), share_OE_le_0_67=(oe <= 0.67).mean(),
                     min_possible_p=float(p.min()), share_p_lt_0_05=(p < 0.05).mean(), share_p_lt_0_01=(p < 0.01).mean(),
                     median_obs_per_1000_idr_res=float((d[f"obs_idr_{a}"] / d.n_idr_res * 1000).median()), median_obs_per_1000_ordprot_res=float((d[f"obs_ordprot_{a}"] / d.n_ordprot_res * 1000).median())))
H = pd.DataFrame(rows); H.to_csv(O / "homorepeat_summary.tsv", sep="\t", index=False, float_format="%.4f")
print(H.to_string(index=False))
cs = d[d.CLASS.isin(keep)].groupby("CLASS").agg(n=("species_prefix", "size"), lc_idr=("lc_share_idr", "median"), lc_ordprot=("lc_share_ordprot", "median"))
cs.to_csv(O / "lowcomplexity_class_summary.tsv", sep="\t", float_format="%.4f")
print("D low-complexity share (median over genomes): IDR", round(d.lc_share_idr.median(), 4), " proteins with no IDR", round(d.lc_share_ordprot.median(), 4))
print(cs.describe().loc[["min", "50%", "max"]].round(4).to_string())
