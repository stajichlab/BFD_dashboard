#!/usr/bin/env python3
"""Write the three IDR Quarto pages (docs/quarto_summary/23_idr_*.qmd) with tables filled from the result TSVs.
Usage: 07_make_pages.py (run from anywhere; paths are relative to this file). Run with /usr/bin/python3.12.
Pages contain plain markdown (no code cells), so they render without a Python kernel."""
from pathlib import Path
import pandas as pd
Q = Path(__file__).resolve().parents[2] / "quarto_summary"; F = Q / "figures" / "idr"
PF = "https://www.ebi.ac.uk/interpro/entry/pfam/{}/"
def md(df, fmt=None, index=False):
    df = df.copy()
    if fmt:
        for c, f in fmt.items(): df[c] = df[c].map(lambda v: f.format(v) if pd.notna(v) else "")
    cols = ([df.index.name or ""] if index else []) + list(df.columns)
    rows = [[str(i)] * index + [str(v) for v in r] for i, r in zip(df.index, df.values)]
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)] + ["| " + " | ".join(r) + " |" for r in rows])
def link(a, n): return f"[{a}]({PF.format(a)}) {n}"
img = lambda n, cap, w="90%": f"![{cap}](figures/idr/{n}){{width={w}}}\n"
def fm(x): return f"{x*100:.1f}"

# ---- page 1: abundance
sp = pd.read_csv(F / "summary_by_PHYLUM.tsv", sep="\t"); sc = pd.read_csv(F / "summary_by_CLASS.tsv", sep="\t")
t1 = sp[["PHYLUM", "n_genomes", "pct_row", "pct_ge30", "pct_ge50", "mean_f_all0", "pct_no_pfam", "pct_disordered_no_pfam", "segs_per_prot", "mean_seg_len"]].copy()
for c in ["pct_row", "pct_ge30", "pct_ge50", "pct_no_pfam", "pct_disordered_no_pfam"]: t1[c] = t1[c] * 100
t1.columns = ["Phylum", "Genomes", "% proteins with an IDR", "% with fraction >= 0.3", "% with fraction >= 0.5", "Mean fraction", "% without Pfam", "% disordered (>= 0.5) and no Pfam", "IDR segments per protein", "Mean segment length (aa)"]
p1 = f"""---
title: "IDR abundance across taxa"
---

Intrinsically disordered regions (IDRs) are taken from the `idp_summary` and `idp` tables of the BFD database. The predictor and its threshold are not recorded in this analysis, so all values are predictions of one tool. A protein without a row counts as fraction 0 (the audit in `docs/analyses/deeploc_idp/` found rows for 59.8% of proteins and a steep rise with protein length; the rule for a missing row was not confirmed). The unit is one genome per genus (`is_genus_rep`, annotated). Values in the tables are medians over those genomes. Pfam hits use a domain i-evalue of 1e-5 or lower.

## Share of proteins with IDRs, by phylum

{img("F1_pct_idr_by_phylum.png", "Per-genome share of proteins with an IDR fraction of at least 0.3, by phylum. Boxes: quartiles with 5th and 95th percentile whiskers; points: genomes.")}
{md(t1, {"Mean fraction": "{:.3f}", "% proteins with an IDR": "{:.1f}", "% with fraction >= 0.3": "{:.1f}", "% with fraction >= 0.5": "{:.1f}", "% without Pfam": "{:.1f}", "% disordered (>= 0.5) and no Pfam": "{:.1f}", "IDR segments per protein": "{:.2f}", "Mean segment length (aa)": "{:.0f}"})}

Reading: Microsporidia have the lowest values (median {sp.pct_ge30.min()*100:.1f}% of proteins at fraction 0.3 or more); Mortierellomycota the highest ({sp.pct_ge30.max()*100:.1f}%). Phyla with few genomes (fewer than 5) are in the table but not interpreted. Small proteins are less often scored (see above), and Microsporidia proteomes are short, so length is a confound. The next figure repeats the comparison inside length bins.

## Inside length bins

{img("F3_pct_idr_by_length_bin.png", "Median share of proteins with an IDR fraction of at least 0.3, within four protein-length bins, by phylum.")}

## Classes

{img("F2_class_heatmap.png", "Class medians (classes with at least 8 genus representatives) of five IDR measures. Colour is a z-score per column; the printed numbers are the medians (percent, or the mean fraction).", "75%")}
Class table: `figures/idr/summary_by_CLASS.tsv`. These class values are cross-sectional and ignore shared ancestry (see the evolution page).
"""
(Q / "23_idr_abundance.qmd").write_text(p1)

# ---- page 2: Pfam and fraction bins
en = pd.read_csv(F / "pfam_enrichment_by_fbin.tsv", sep="\t"); top = pd.read_csv(F / "pfam_top_per_fbin.tsv", sep="\t")
nop = en[en.acc == "NO_PFAM"].sort_values("fbin")
FB = ["no IDR row"] + [f"{a/10:.1f}-{(a+1)/10:.1f}" for a in range(10)]
t2 = pd.DataFrame({"IDR fraction bin": [FB[b] for b in nop.fbin], "Proteins with no Pfam": nop.obs.astype(int), "Expected (length-matched)": nop.exp.round(0).astype(int), "log2 obs/exp": nop.log2_obs_exp.round(2)})
rows = []
for b, d in top.groupby("fbin"):
    rows.append({"IDR fraction bin": FB[b], "Top families (log2 obs/exp)": "; ".join(f"{link(r.acc, r.pname)} ({r.log2_obs_exp:.1f})" for r in d.head(4).itertuples())})
dr = pd.read_csv(F / "pfam_idr_ranked.tsv", sep="\t")
tt = dr.nlargest(15, "excess_f")[["acc", "pname", "n_prot", "n_genomes", "excess_f", "dom_frac_in_idr"]]
bt = dr.nsmallest(15, "excess_f")[["acc", "pname", "n_prot", "n_genomes", "excess_f", "dom_frac_in_idr"]]
for d in (tt, bt): d["acc"] = [link(a, n) for a, n in zip(d.acc, d.pname)]
tt, bt = tt.drop(columns="pname"), bt.drop(columns="pname")
for d in (tt, bt): d.columns = ["Family", "Proteins", "Genomes", "IDR fraction excess", "Domain residues inside an IDR (share)"]
fmt2 = {"IDR fraction excess": "{:+.3f}", "Domain residues inside an IDR (share)": "{:.2f}", "Proteins": "{:,.0f}", "Genomes": "{:,.0f}"}
p2 = f"""---
title: "Pfam domains and IDR content"
---

Question: which Pfam families go with proteins of a given IDR fraction? Proteins are placed in bins of IDR fraction (a bin per 0.1 step; "no IDR row" is its own bin). For each family and bin, the observed count of proteins is compared with the count expected from the family's protein-length mix (the share of each fraction bin inside each length bin, over all proteins). The ratio is shown as log2(observed/expected). Each protein counts once per family. Data: genus representatives (1,696 genomes, 18.8 million proteins); families with at least 1,000 proteins. This is an association; it does not say that the domain causes the disorder.

## Sweep through IDR fraction bins

{img("D1_pfam_by_fraction_bin.png", "Families most enriched in six IDR fraction bins (up to six per bin, observed at least 30 times, q below 0.01). Brown: more proteins than expected for their length; green: fewer. The colour scale is clipped at plus or minus 3.", "80%")}
{md(pd.DataFrame(rows))}

Full table: `figures/idr/pfam_enrichment_by_fbin.tsv` (all families and bins, with z-scores). The q-value is a Benjamini-Hochberg rank adjustment over all family-bin tests and is used for ranking; it was not checked against a permutation null.

## Proteins without a Pfam domain

{img("D2_no_pfam_by_fraction_bin.png", "Share of proteins with no Pfam domain, by protein IDR-fraction bin.", "60%")}
{md(t2, {"Proteins with no Pfam": "{:,}", "Expected (length-matched)": "{:,}"})}

## Families whose proteins are the most and least disordered

{img("F4_pfam_disorder_excess.png", "Pfam families with the highest and lowest excess of IDR fraction. Excess is the mean protein IDR fraction minus the average for proteins of the same length bin.")}
Most disordered:

{md(tt, fmt2)}

Least disordered:

{md(bt, fmt2)}

{img("F5_pfam_abundance_vs_excess.png", "Family abundance against IDR fraction excess.", "55%")}
## How domains sit next to IDRs

{img("D3_domain_context.png", "Left: share of domain copies with an IDR segment within 30 aa upstream or downstream. Right: mean relative position of the domain in the protein against the share of domains that overlap an IDR segment. One point per family with at least 500 domains.")}
Table: `figures/idr/domain_context_ranked.tsv`. A family far above the diagonal on the left is flanked on one side only. This describes position in the predicted structure and does not test function.
"""
(Q / "24_idr_pfam.qmd").write_text(p2)

# ---- page 3: placement, composition, evolution
pl = pd.read_csv(F / "placement_segment_share_by_phylum.tsv", sep="\t").set_index("PHYLUM")
ps = pd.read_csv(F / "phylo_signal.tsv", sep="\t") if (F / "phylo_signal.tsv").exists() else None
pic = pd.read_csv(F / "pic_correlations.tsv", sep="\t") if (F / "pic_correlations.tsv").exists() else None
comp = pd.read_csv(F / "composition_idr_vs_gc_spearman.tsv", sep="\t", index_col=0)
cbp = pd.read_csv(F / "composition_log2_idr_vs_ordered_by_phylum.tsv", sep="\t", index_col=0)
plt_ = (pl * 100).round(1); plt_.columns = [c + " (%)" for c in plt_.columns]; plt_.index.name = "Phylum"
ca = cbp["all"].sort_values(); cs = comp["spearman_rho"].sort_values()
ev = ""
if ps is not None:
    ps2 = ps[["label", "n", "blomberg_K", "K_perm_p", "pagel_lambda"]].copy(); ps2.columns = ["Trait", "Tips", "Blomberg K", "Permutation p (999)", "Pagel lambda"]
    pic2 = pic[["trait_a", "trait_b", "tip_pearson_r", "pic_r"]].copy(); pic2.columns = ["Trait A", "Trait B", "Correlation over tips", "Correlation over independent contrasts"]
    ev = f"""## Evolution of IDR content

Tree: the odb12 candidate reference tree (FastTree, 80 markers; unrooted tree rooted on five non-fungal outgroups). Tips: genus representatives and PASA second tips with IDR data. The 135 tips removed are the 130 flagged for marker occupancy below 0.5, the five outgroups, and tips without IDR data. {int(ps.n.iloc[0]):,} tips remain. This is one FastTree topology without a noise baseline (the repeat runs are not finished), so the results below carry that uncertainty.

{img("E2_circular_tree.png", "Genus-representative tree. Rings from the tree outward: phylum, share of proteins with an IDR fraction of at least 0.3, genome GC.", "85%")}
Phylogenetic signal (the trait is more similar between related tips than random):

{md(ps2, {"Blomberg K": "{:.2f}", "Permutation p (999)": "{:.3f}", "Pagel lambda": "{:.3f}"})}

Pagel lambda near 1 means the trait follows the tree as expected under Brownian motion; Blomberg K below 1 means closely related tips are less similar than that model predicts. The K p-value of 0.001 is the smallest value 999 permutations can give.

Does IDR content move together with other genome traits once ancestry is removed? Phylogenetic independent contrasts (Felsenstein) give the answer; the tip correlation is shown for comparison.

{img("E1_pic_matrix.png", "Correlation of phylogenetic independent contrasts between IDR traits and genome traits.", "60%")}
{md(pic2, {"Correlation over tips": "{:+.2f}", "Correlation over independent contrasts": "{:+.2f}"})}

Reading: a large tip correlation that falls toward 0 over contrasts means the relation is carried by deep clade differences and not by repeated changes along branches. Contrasts need correct branch lengths; FastTree lengths on this tree are not validated here.
"""
p3 = f"""---
title: "IDR placement, composition and evolution"
---

Same data and unit as the abundance page (one genome per genus; IDR predictions from `idp` and `idp_summary`).

## Where IDR segments lie in proteins

A segment is N-terminal if it starts within 10 aa of the start, C-terminal if it ends within 9 aa of the end, "whole" if it covers at least 90% of the protein, and internal otherwise.

{img("P1_placement_by_phylum.png", "Share of IDR segments (left) and of IDR residues (right) in each placement class, by phylum.")}
{md(plt_, index=True)}

{img("P2_position_profile.png", "Distribution of IDR residues along the relative protein length (segment midpoints, 20 bins), for the seven phyla with the most genomes.", "65%")}
{img("P3_segment_length.png", "Segment length distribution (log2 bins).", "60%")}
## Composition of IDR segments

Amino-acid shares inside IDR residues are compared with residues of proteins that have no IDR segment (log2 ratio). Positive: more frequent in IDRs.

{img("C1_composition_by_phylum.png", "Log2 ratio of amino-acid frequency in IDR residues to frequency in proteins with no IDR, by phylum.", "75%")}
In all genomes pooled the most enriched residues are {', '.join(f'{a} ({v:+.2f})' for a, v in ca.tail(4)[::-1].items())}; the most depleted are {', '.join(f'{a} ({v:+.2f})' for a, v in ca.head(4).items())} (log2 ratios).

{img("C2_idr_composition_vs_gc.png", "Spearman correlation across genomes between the share of each amino acid among IDR residues and the genome GC content.", "55%")}
The IDR amino-acid shares follow genome GC strongly (for example {', '.join(f'{a} rho {v:+.2f}' for a, v in cs.tail(3)[::-1].items())} and {', '.join(f'{a} rho {v:+.2f}' for a, v in cs.head(3).items())}). The earlier DeepLoc/IDR analysis found only a mixed link between genome-wide IDR fraction and GC (rho 0.19); this figure shows that the composition inside IDRs, as opposed to their amount, tracks GC.

{ev}
## Limits

- Predictions, not experiments; one predictor whose settings are not recorded here.
- A missing IDR row is read as no IDR; not confirmed.
- Cross-sectional summaries over genomes ignore ancestry; only the evolution section corrects for it.
- Assembly and annotation quality differ between genomes. Short or fragmented gene sets (see `docs/phylo/odb12/followups_report.md`) change IDR statistics.
"""
(Q / "25_idr_placement_evolution.qmd").write_text(p3)
print("pages written")
