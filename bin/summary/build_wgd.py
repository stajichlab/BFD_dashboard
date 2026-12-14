#!/usr/bin/env python3.12
"""Genome duplication (paralogoscope dS) tables and figures for the Quarto site.

Usage: build_wgd.py [--db db/BFD.duckdb] [--out DIR] [--suppress config/summary_suppress.tsv]

Reads the views wgd_ks_summary and wgd_ks_nodes (parquet, final paralogoscope tables of 2026-12-10) and
v_genome_labels from the local BFD DuckDB. Writes under DIR (the same tree that make_figures.py writes):
  tables/wgd/wgd_genome.tsv          one row per genome: taxonomy, flags, node counts, bin shares
  tables/wgd/wgd_hist.json           per-genome 70-bin node-dS histogram, for the genome picker (Observable)
  tables/wgd/wgd_clade_hist_<rank>.tsv   genome-weighted mean of normalised histograms, per clade
  tables/wgd/wgd_clade_summary_<rank>.tsv  per clade: n genomes and mean bin shares
  tables/wgd/wgd_flags.tsv           genomes with the highest young-paralog and identical-copy shares
  tables/wgd/wgd_checks.tsv          the regression checks (histogram sums against the summary table)
  figures/wgd/W*.png|svg|json        figures

Rules (plan-handoff-wgd.md, owner decisions assumed and stated on the pages):
  * nodes of giant families (giant_family = 1) are left out of every dS shape; they are counted per genome;
  * a node dS is dS_mean of a tree node with n_valid > 0; dS = 0 tree nodes and identical groups are counted
    apart, never put in a histogram bin;
  * bins: 70 log-spaced bins, edges exp(linspace(ln 0.005, ln 2.5, 71)); values below 0.005 and above
    2.5 (none expected: the method gate is 2.5) are counted apart (n_below_floor, n_above_ceiling), not clipped;
  * clade means use representative genomes, no hybrids, no sampled giant families, and at least MIN_NODES
    histogram nodes (200, the cut of the exploration report's mixture fits); a clade needs MIN_GENOMES genomes.
"""
import argparse
import json
import sys
from pathlib import Path

import duckdb
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from suppress import drop_suppressed, load_suppress  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
LO, HI, NB = 0.005, 2.5, 70
EDGES = np.exp(np.linspace(np.log(LO), np.log(HI), NB + 1))
CENTERS = np.sqrt(EDGES[:-1] * EDGES[1:])
MIN_NODES = 200
MIN_GENOMES = 5          # genomes per clade for a mean histogram
LOW_PAIRS = 100          # fewer kept pairs than this: weak genome
SAT_FROM = 1.5           # dS above this is shaded: no position claim
# Group bins used for shares. Bin edges fall on histogram bin boundaries only approximately, so the shares
# are computed from the node values in SQL, not from the histogram.
GROUPS = [("Z", "dS = 0 (identical copies and zero-dS nodes)"), ("H", "0 to 0.05"), ("Y", "0.05 to 0.3"),
          ("MID", "0.3 to 1.5"), ("OLD", "1.5 to 2.5"), ("BEYOND", "no usable dS")]
GROUP_COLORS = {"Z": "#444444", "H": "#d95f02", "Y": "#e6ab02", "MID": "#1b9e77", "OLD": "#9ecae1", "BEYOND": "#d9d9d9"}
RANKS = ("class", "order")


def read_db(db):
    con = duckdb.connect(str(db), read_only=True)
    node_sql = f"""
    WITH n AS (
      SELECT species_prefix,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 0) AS n_tree,
        count(*) FILTER (WHERE kind = 'identical') AS n_ident,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 1) AS n_giant,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 0 AND n_valid = 0) AS n_no_ds,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 0 AND n_valid > 0 AND dS_mean = 0) AS n_zero_tree,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 0 AND n_valid > 0 AND dS_mean > 0 AND dS_mean < {LO}) AS n_below_floor,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 0 AND n_valid > 0 AND dS_mean > {HI}) AS n_above_ceiling,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 0 AND n_valid > 0 AND dS_mean > 0 AND dS_mean <= 0.05) AS n_H,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 0 AND n_valid > 0 AND dS_mean > 0.05 AND dS_mean <= 0.3) AS n_Y,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 0 AND n_valid > 0 AND dS_mean > 0.3 AND dS_mean <= {SAT_FROM}) AS n_MID,
        count(*) FILTER (WHERE kind = 'tree' AND giant_family = 0 AND n_valid > 0 AND dS_mean > {SAT_FROM}) AS n_OLD
      FROM wgd_ks_nodes GROUP BY 1)
    SELECT s.species_prefix, s.genome, s.hybrid, s.giant_sampled, s.n_pairs, s.n_pairs_with_ds, s.n_families,
           s.n_identical_groups, s.n_genes_in_identical_groups, s.largest_identical_group,
           l.PHYLUM AS phylum, l.CLASS AS class, l.ORDER_ AS "order", l.FAMILY AS family, l.GENUS AS genus,
           l.SPECIES AS species, l.STRAIN AS strain, coalesce(l.is_representative, false) AS is_representative,
           n.* EXCLUDE (species_prefix)
    FROM wgd_ks_summary s
    LEFT JOIN v_genome_labels l ON l.LOCUSTAG = s.species_prefix
    LEFT JOIN n ON n.species_prefix = s.species_prefix"""
    genome = con.sql(node_sql).df()
    hist_sql = f"""
    SELECT species_prefix,
      least(greatest(floor((ln(dS_mean) - ln({LO})) / ((ln({HI}) - ln({LO})) / {NB}))::INT, 0), {NB - 1}) AS bin,
      count(*) AS n
    FROM wgd_ks_nodes
    WHERE kind = 'tree' AND n_valid > 0 AND dS_mean > 0 AND giant_family = 0 AND dS_mean >= {LO} AND dS_mean <= {HI}
    GROUP BY 1, 2"""
    hist = con.sql(hist_sql).df()
    con.close()
    return genome, hist


def hist_matrix(genome, hist):
    idx = {p: i for i, p in enumerate(genome["species_prefix"])}
    m = np.zeros((len(genome), NB), dtype=np.int64)
    for p, b, n in zip(hist["species_prefix"], hist["bin"], hist["n"]):
        if p in idx:
            m[idx[p], int(b)] = n
    return m


def finish_genome(g, m):
    g = g.copy()
    for c in g.columns:
        if c.startswith("n_") and c not in ("n_pairs",) and g[c].dtype.kind == "f":
            g[c] = g[c].fillna(0).astype(int)
    g["n_hist"] = m.sum(axis=1)
    g["n_nodes_all"] = g["n_tree"] + g["n_ident"]          # nodes the shares are taken over (giant nodes excluded)
    g["n_Z"] = g["n_ident"] + g["n_zero_tree"]
    tot = g["n_nodes_all"].replace(0, np.nan)
    g["n_usable"] = g["n_Z"] + g["n_H"] + g["n_Y"] + g["n_MID"] + g["n_OLD"]
    for k in ("Z", "H", "Y", "MID", "OLD"):
        g[f"share_{k}"] = g[f"n_{k}"] / tot
    g["share_BEYOND"] = g["n_no_ds"] / tot
    g["frac_with_ds"] = g["n_usable"] / tot
    g["ident_share"] = g["n_ident"] / tot
    g["weak"] = g["n_pairs"] < LOW_PAIRS
    g["has_taxonomy"] = g["class"].notna()
    g["eligible_clade"] = (g["is_representative"] & (g["hybrid"] == 0) & (g["giant_sampled"] == 0)
                           & (g["n_hist"] >= MIN_NODES) & g["has_taxonomy"])
    return g


def checks(g, m, rng_seed=1, n=20):
    """Histogram sum + below floor + above ceiling must equal nodes with dS > 0 (n_H + n_Y + n_MID + n_OLD).
    n_H counts dS in (0, 0.05], so it includes the below-floor nodes; the identity is exact for every genome."""
    rows = []
    pos = g["n_H"] + g["n_Y"] + g["n_MID"] + g["n_OLD"]
    lhs = g["n_hist"] + g["n_below_floor"]   # bins cover [LO, HI]; nodes above HI are in n_OLD
    rhs = pos - g["n_above_ceiling"]
    bad = (lhs != rhs)
    rows.append(("all_genomes_hist_plus_below_floor_equals_positive_nodes_minus_ceiling", len(g), int(bad.sum())))
    sub = g.sample(min(n, len(g)), random_state=rng_seed)
    rows.append((f"random_{len(sub)}_genomes_same_identity", len(sub), int((lhs.loc[sub.index] != rhs.loc[sub.index]).sum())))
    tot = g["n_hist"] + g["n_below_floor"] + g["n_above_ceiling"] + g["n_zero_tree"] + g["n_no_ds"] + g["n_ident"]
    rows.append(("all_genomes_every_node_counted_once", len(g), int((tot != g["n_nodes_all"]).sum())))
    return pd.DataFrame(rows, columns=["check", "n_genomes", "n_failed"])


def clade_tables(g, m):
    out = {}
    elig = g[g["eligible_clade"]]
    for rank in RANKS:
        rows, summ = [], []
        for name, sub in elig.groupby(rank):
            if len(sub) < MIN_GENOMES:
                continue
            h = m[sub.index.values].astype(float)
            norm = h / h.sum(axis=1, keepdims=True)
            mean = norm.mean(axis=0)
            rows.append(pd.DataFrame({"clade": name, "bin": range(NB), "ds_lo": EDGES[:-1], "ds_hi": EDGES[1:],
                                      "mean_share": mean, "n_genomes": len(sub)}))
            s = {"clade": name, "phylum": sub["phylum"].mode().iat[0], "n_genomes": len(sub)}
            for k in ("Z", "H", "Y", "MID", "OLD", "BEYOND"):
                s[f"mean_share_{k}"] = sub[f"share_{k}"].mean()
            s["mean_frac_with_ds"] = sub["frac_with_ds"].mean()
            s["mean_ident_share"] = sub["ident_share"].mean()
            summ.append(s)
        out[rank] = (pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(), pd.DataFrame(summ))
    return out


def save(fig, folder, name, stats=None):
    for ext in ("png", "svg"):
        fig.savefig(folder / f"{name}.{ext}", dpi=200 if ext == "png" else None, bbox_inches="tight")
    plt.close(fig)
    side = {"name": name, "level": "wgd", "kind": "figure", "topic": "duplication", "stat": None,
            "scope": "representatives", "n_genomes": None, "n_groups": None, "pooled_share": None,
            "signal": None, "signal_kind": None}
    side.update(stats or {})
    (folder / f"{name}.json").write_text(json.dumps(side))


POS = CENTERS < SAT_FROM      # bins that carry position information
NPOS = int(POS.sum())


def _pos_matrix(hist_by_clade, clades):
    """Rows = clades, columns = bins below 1.5; each row divided by its own sum, so a row is the shape of the
    node dS distribution among nodes with 0.005 <= dS < 1.5."""
    rows = []
    for c in clades:
        y = hist_by_clade[hist_by_clade["clade"] == c].sort_values("bin")["mean_share"].to_numpy()[:NPOS]
        rows.append(y / y.sum() if y.sum() > 0 else y)
    return np.vstack(rows)


def fig_ridgeline(hist_by_clade, summ, folder, rank, name, min_genomes=10, max_clades=30):
    s = summ[summ["n_genomes"] >= min_genomes].sort_values("n_genomes", ascending=False).head(max_clades)
    if s.empty:
        return
    clades = list(s["clade"])
    mat = _pos_matrix(hist_by_clade, clades)
    fig, ax = plt.subplots(figsize=(7.2, 0.33 * len(clades) + 1.6))
    for i, y in enumerate(mat):
        y = y / y.max() * 1.8 if y.max() > 0 else y
        base = len(clades) - 1 - i
        ax.fill_between(CENTERS[POS], base, base + y, color="#3b6ea5", alpha=0.75, lw=0)
        ax.plot(CENTERS[POS], base + y, color="#1f3b5c", lw=0.6)
    ax.set_xscale("log")
    ax.set_xlim(LO, SAT_FROM)
    ax.set_yticks([len(clades) - 1 - i for i in range(len(clades))])
    ax.set_yticklabels([f"{c} (n = {n})" for c, n in zip(s["clade"], s["n_genomes"])], fontsize=7)
    ax.set_xlabel("node mean dS (yn00, log scale), 0.005 to 1.5")
    ax.set_title(f"Node dS by {rank}: genome-weighted mean histogram, nodes with dS below 1.5 (each ridge scaled to its own peak)", fontsize=7.5)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, folder, name, {"n_genomes": int(s["n_genomes"].sum()), "n_groups": len(clades)})


def fig_heatmap(hist_by_clade, summ, folder, name, min_genomes=10, max_clades=45):
    s = summ[summ["n_genomes"] >= min_genomes].sort_values("n_genomes", ascending=False).head(max_clades)
    s = s.sort_values(["phylum", "clade"])
    if s.empty:
        return
    mat = _pos_matrix(hist_by_clade, list(s["clade"]))
    fig, ax = plt.subplots(figsize=(7.2, 0.2 * len(s) + 1.8))
    im = ax.pcolormesh(EDGES[:NPOS + 1], np.arange(len(s) + 1), mat, cmap="viridis", shading="flat")
    ax.set_xscale("log")
    ax.set_yticks(np.arange(len(s)) + 0.5)
    ax.set_yticklabels([f"{c} ({p[:4]}, n = {n})" for c, p, n in zip(s["clade"], s["phylum"], s["n_genomes"])], fontsize=6.5)
    ax.invert_yaxis()
    ax.set_xlabel("node mean dS (log scale), 0.005 to 1.5")
    cb = fig.colorbar(im, ax=ax, pad=0.01)
    cb.set_label("share of the clade's nodes with dS below 1.5, per bin", fontsize=7)
    ax.set_title("Node dS by order (phylum prefix, n genomes); rows sum to 1", fontsize=8)
    save(fig, folder, name, {"n_genomes": int(s["n_genomes"].sum()), "n_groups": len(s)})


def fig_composition(summ, folder, name, min_genomes=10, max_clades=30):
    s = summ[summ["n_genomes"] >= min_genomes].sort_values("n_genomes", ascending=False).head(max_clades)
    s = s.sort_values("mean_frac_with_ds")
    if s.empty:
        return
    fig, ax = plt.subplots(figsize=(7.2, 0.28 * len(s) + 1.6))
    left = np.zeros(len(s))
    for k, label in GROUPS:
        v = s[f"mean_share_{k}"].to_numpy()
        ax.barh(range(len(s)), v, left=left, color=GROUP_COLORS[k], label=label, height=0.8)
        left += v
    ax.set_yticks(range(len(s)))
    ax.set_yticklabels([f"{c} (n = {n})" for c, n in zip(s["clade"], s["n_genomes"])], fontsize=7)
    ax.set_xlim(0, 1)
    ax.set_xlabel("mean share of nodes per genome (nodes of sampled giant families left out)")
    ax.legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=3, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, folder, name, {"n_genomes": int(s["n_genomes"].sum()), "n_groups": len(s)})


def fig_young_box(g, folder, name, min_genomes=10, max_clades=25):
    e = g[g["eligible_clade"]]
    top = e["class"].value_counts()
    keep = [c for c in top.index if top[c] >= min_genomes][:max_clades]
    if not keep:
        return
    order = e[e["class"].isin(keep)].groupby("class")["share_Y"].median().sort_values().index
    data = [e.loc[e["class"] == c, "share_Y"].to_numpy() for c in order]
    fig, ax = plt.subplots(figsize=(7.2, 0.28 * len(order) + 1.6))
    ax.boxplot(data, vert=False, showfliers=False, patch_artist=True, boxprops=dict(facecolor="#e6ab02", alpha=0.7),
               medianprops=dict(color="black"))
    ax.set_yticklabels([f"{c} (n = {len(d)})" for c, d in zip(order, data)], fontsize=7)
    ax.set_xlabel("share of all nodes with node dS in (0.05, 0.3] (young paralogs), one value per genome")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, folder, name, {"n_genomes": int(sum(len(d) for d in data)), "n_groups": len(order)})


def fig_identical(g, folder, name, min_genomes=10, max_clades=25):
    e = g[g["eligible_clade"]]
    top = e["class"].value_counts()
    keep = [c for c in top.index if top[c] >= min_genomes][:max_clades]
    if not keep:
        return
    order = e[e["class"].isin(keep)].groupby("class")["ident_share"].median().sort_values().index
    data = [e.loc[e["class"] == c, "ident_share"].to_numpy() for c in order]
    fig, ax = plt.subplots(figsize=(7.2, 0.28 * len(order) + 1.6))
    ax.boxplot(data, vert=False, showfliers=False, patch_artist=True, boxprops=dict(facecolor="#777777", alpha=0.7),
               medianprops=dict(color="black"))
    ax.set_yticklabels([f"{c} (n = {len(d)})" for c, d in zip(order, data)], fontsize=7)
    ax.set_xlabel("identical-CDS groups as a share of all nodes, one value per genome")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, folder, name, {"n_genomes": int(sum(len(d) for d in data)), "n_groups": len(order)})


def fig_coverage(g, folder, name):
    e = g[g["eligible_clade"] | (g["is_representative"] & g["has_taxonomy"])]
    order = e.groupby("phylum")["frac_with_ds"].median().sort_values().index
    order = [p for p in order if (e["phylum"] == p).sum() >= 5]
    data = [e.loc[e["phylum"] == p, "frac_with_ds"].dropna().to_numpy() for p in order]
    fig, ax = plt.subplots(figsize=(7.2, 0.3 * len(order) + 1.4))
    ax.boxplot(data, vert=False, showfliers=False, patch_artist=True, boxprops=dict(facecolor="#3b6ea5", alpha=0.7),
               medianprops=dict(color="black"))
    ax.set_yticklabels([f"{p} (n = {len(d)})" for p, d in zip(order, data)], fontsize=7)
    ax.set_xlabel("share of nodes with a usable dS (the rest lie beyond the identity window of the method)")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, folder, name, {"n_genomes": int(sum(len(d) for d in data)), "n_groups": len(order)})


def fig_scatter(g, folder, name):
    e = g[g["eligible_clade"]]
    fig, ax = plt.subplots(figsize=(6.2, 4.6))
    ax.scatter(e["share_Y"] + 1e-4, e["ident_share"] + 1e-4, s=4, alpha=0.35, color="#3b6ea5", lw=0)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("young share: nodes with dS in (0.05, 0.3] / all nodes (+1e-4)")
    ax.set_ylabel("identical-group share of all nodes (+1e-4)")
    ax.spines[["top", "right"]].set_visible(False)
    save(fig, folder, name, {"n_genomes": len(e)})


def flags_table(g, top=40):
    e = g[g["eligible_clade"]].copy()
    cols = ["species_prefix", "genome", "phylum", "class", "order", "n_nodes_all", "n_hist", "share_Y", "ident_share",
            "n_identical_groups", "largest_identical_group"]
    a = e.sort_values("share_Y", ascending=False).head(top)[cols].assign(reason="highest young share")
    b = e.sort_values("ident_share", ascending=False).head(top)[cols].assign(reason="highest identical-group share")
    return pd.concat([a, b], ignore_index=True)


def write_hist_json(g, m, path):
    cols = ["species_prefix", "species", "strain", "phylum", "class", "order", "is_representative", "hybrid", "giant_sampled",
            "weak", "n_pairs", "n_hist", "n_zero_tree", "n_ident", "n_no_ds", "n_below_floor", "n_above_ceiling", "n_giant",
            "eligible_clade"]
    rows = []
    for i, r in g.reset_index(drop=True).iterrows():
        d = {c: (None if pd.isna(r[c]) else (r[c].item() if hasattr(r[c], "item") else r[c])) for c in cols}
        d["h"] = m[i].tolist()
        d["name"] = r["genome"]
        rows.append(d)
    payload = {"edges": EDGES.round(6).tolist(), "min_nodes": MIN_NODES, "rows": rows}
    path.write_text(json.dumps(payload, separators=(",", ":")))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", default=str(ROOT / "db" / "BFD.duckdb"))
    ap.add_argument("--out", default=str(ROOT / "docs" / "quarto_summary"))
    ap.add_argument("--suppress", default=None)
    a = ap.parse_args(argv)
    out = Path(a.out)
    tdir, fdir = out / "tables" / "wgd", out / "figures" / "wgd"
    tdir.mkdir(parents=True, exist_ok=True)
    fdir.mkdir(parents=True, exist_ok=True)

    genome, hist = read_db(a.db)
    genome, n_sup = drop_suppressed(genome, load_suppress(a.suppress))
    genome = genome.reset_index(drop=True)
    m = hist_matrix(genome, hist)
    g = finish_genome(genome, m)
    print(f"genomes {len(g)} (suppressed {n_sup}); with taxonomy {int(g['has_taxonomy'].sum())}; "
          f"eligible for clade means {int(g['eligible_clade'].sum())}", flush=True)

    chk = checks(g, m)
    chk.to_csv(tdir / "wgd_checks.tsv", sep="\t", index=False)
    print(chk.to_string(index=False), flush=True)
    if chk["n_failed"].sum():
        sys.exit("regression check failed; see tables/wgd/wgd_checks.tsv")

    drop = ["species_prefix", "genome", "species", "strain", "phylum", "class", "order", "family", "genus"]
    g.drop(columns=[]).to_csv(tdir / "wgd_genome.tsv", sep="\t", index=False, float_format="%.6g")
    write_hist_json(g, m, tdir / "wgd_hist.json")
    flags_table(g).to_csv(tdir / "wgd_flags.tsv", sep="\t", index=False, float_format="%.6g")

    ct = clade_tables(g, m)
    for rank, (h, s) in ct.items():
        h.to_csv(tdir / f"wgd_clade_hist_{rank}.tsv", sep="\t", index=False, float_format="%.6g")
        s.sort_values("n_genomes", ascending=False).to_csv(tdir / f"wgd_clade_summary_{rank}.tsv", sep="\t", index=False,
                                                           float_format="%.6g")
    hc, sc = ct["class"]
    ho, so = ct["order"]
    fig_ridgeline(hc, sc, fdir, "class", "W01_ridgeline_class")
    fig_ridgeline(ho, so, fdir, "order", "W02_ridgeline_order", min_genomes=15, max_clades=40)
    fig_heatmap(ho, so, fdir, "W03_heatmap_order")
    fig_composition(sc, fdir, "W04_composition_class")
    fig_young_box(g, fdir, "W05_young_share_class")
    fig_identical(g, fdir, "W06_identical_share_class")
    fig_coverage(g, fdir, "W07_usable_share_phylum")
    fig_scatter(g, fdir, "W08_young_vs_identical")
    print(f"wrote {tdir} and {fdir}", flush=True)


if __name__ == "__main__":
    main()
