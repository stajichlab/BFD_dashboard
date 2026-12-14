"""Tests for build_wgd.py on synthetic tables (no database)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_wgd as b  # noqa: E402


def _genomes():
    cols = dict(species_prefix=["A", "B", "C"], genome=["a", "b", "c"], hybrid=[0, 0, 1], giant_sampled=[0, 0, 0],
                n_pairs=[500, 50, 500], phylum=["P"] * 3, **{"class": ["K"] * 3}, order=["O"] * 3,
                is_representative=[True, True, True])
    g = pd.DataFrame(cols)
    # counts: tree nodes, identical, no dS, zero tree, below floor, above ceiling, H, Y, MID, OLD, giant
    for k, v in dict(n_tree=[100, 100, 100], n_ident=[2, 0, 1], n_giant=[0, 0, 0], n_no_ds=[40, 40, 40],
                     n_zero_tree=[1, 0, 0], n_below_floor=[2, 0, 0], n_above_ceiling=[0, 0, 0],
                     n_H=[3, 0, 0], n_Y=[20, 20, 20], n_MID=[16, 16, 16], n_OLD=[20, 24, 24]).items():
        g[k] = v
    return g


def _hist(g):
    m = np.zeros((len(g), b.NB), dtype=np.int64)
    m[:, 10] = [1, 0, 0]          # A: 1 node in a bin, n_H counts the 2 below-floor nodes too
    m[:, 30] = [58, 60, 60]
    return m


def test_bin_edges_and_floor():
    assert len(b.EDGES) == b.NB + 1
    assert abs(b.EDGES[0] - 0.005) < 1e-12 and abs(b.EDGES[-1] - 2.5) < 1e-9


def test_finish_genome_flags_and_shares():
    g = _genomes()
    m = _hist(g)
    f = b.finish_genome(g, m)
    assert list(f["weak"]) == [False, True, False]
    assert f.loc[0, "n_Z"] == 3                       # 2 identical + 1 zero-dS tree node
    assert abs(f.loc[0, "ident_share"] - 2 / 102) < 1e-12
    assert not f.loc[2, "eligible_clade"]             # hybrid
    assert not f.loc[1, "eligible_clade"]             # fewer than 200 nodes in the histogram


def test_checks_detect_a_broken_histogram():
    g = _genomes()
    m = _hist(g)
    f = b.finish_genome(g, m)
    m2 = m.copy()
    m2[0, 5] += 7
    f2 = b.finish_genome(g, m2)
    bad = b.checks(f2, m2)
    assert int(bad.iloc[0]["n_failed"]) >= 1          # the identity of the first check breaks for every genome that changed


def test_clade_tables_need_min_genomes():
    g = _genomes()
    g["eligible_clade"] = True
    g["share_Z"] = g["share_H"] = g["share_Y"] = g["share_MID"] = g["share_OLD"] = g["share_BEYOND"] = 0.1
    g["frac_with_ds"] = g["ident_share"] = 0.1
    m = _hist(g)
    out = b.clade_tables(g, m)
    assert out["class"][1].empty                      # 3 genomes < MIN_GENOMES
