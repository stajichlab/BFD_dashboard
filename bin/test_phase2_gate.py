import random, sys, os
sys.path.insert(0, os.path.dirname(__file__))
import importlib.util, types
# import only the helper functions without running the script body
src = open(os.path.join(os.path.dirname(__file__), "phase2_gate.py")).read().split("ap = argparse")[0]
ns = {}; exec(src, ns)
def di(s):
    from collections import Counter; return Counter(zip(s, s[1:]))
def test_dshuf_preserves_dinucleotides_and_ends():
    rng = random.Random(3)
    for s in ["ACGTACGGATTACCAGT"*3, "AAAACCCCGGGGTTTT", "ATATATATATGCGCGCGC"]:
        t = ns["dshuf"](s, rng)
        assert di(t) == di(s) and t[0] == s[0] and t[-1] == s[-1] and len(t) == len(s)
def test_dshuf_changes_sequence():
    rng = random.Random(1); s = "ACGTTGCAAGCTTCGAACGTACGT"*3
    assert any(ns["dshuf"](s, rng) != s for _ in range(5))
def test_kmer_freqs_sum_to_one_per_k():
    X = ns["kmer_matrix"](["ACGT"*15, "AAAA"*15], (1, 2))
    assert abs(X[0, :4].sum() - 1) < 1e-6 and abs(X[0, 4:].sum() - 1) < 1e-6 and X[1, 0] == 1
def test_weighted_auc_perfect_and_random():
    import numpy as np
    y = np.array([0, 0, 1, 1]); assert ns["wauc"](y, np.ones(4)) == 1.0
    assert ns["wauc"](np.array([1, 0, 1, 0]), np.ones(4)) == 0.25
