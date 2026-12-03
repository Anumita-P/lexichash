#!/usr/bin/env python3
"""Checks of lh_eval.secondary_metrics on small cases with known answers."""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "evaluation"))
import lh_eval as E

n = 6
m = n * (n - 1) // 2
theta = np.zeros(m); label = np.zeros(m, dtype=np.uint8)
for r, (i, j, t) in enumerate([(0, 1, .9), (0, 2, .7), (1, 2, .5), (3, 4, .3), (4, 5, .25)]):
    theta[E.pair_index(i, j, n)] = t; label[E.pair_index(i, j, n)] = 1

# 1. a score that is a monotone function of theta: correlations 1, top-k overlap 1
s = theta * 10
r = E.secondary_metrics(s, theta, label, k=5)
assert abs(r["spearman"] - 1) < 1e-12 and abs(r["pearson"] - 1) < 0.2 and r["topk_overlap"] == 1.0, r
assert abs(E.secondary_metrics(np.exp(theta), theta, label, k=5)["spearman"] - 1) < 1e-12
# 2. reversed order: Spearman -1
r = E.secondary_metrics(1.0 / np.where(theta > 0, theta, 1), theta, label, k=5)
assert abs(r["spearman"] + 1) < 1e-12, r
# 3. unscored true pairs are left out of the correlation, and counted
s = theta.copy(); s[E.pair_index(4, 5, n)] = 0
assert E.secondary_metrics(s, theta, label, k=4)["n_corr_pairs"] == 4
# 4. ties: a constant score has undefined correlation (NaN) and a top-k overlap that does not depend on pair order
s = np.ones(m)
r1 = E.secondary_metrics(s, theta, label, k=3, n_perm=200, seed=1)
r2 = E.secondary_metrics(s[::-1].copy(), theta[::-1].copy(), label[::-1].copy(), k=3, n_perm=200, seed=2)
assert np.isnan(r1["spearman"]) and abs(r1["topk_overlap"] - r2["topk_overlap"]) < 0.1, (r1, r2)
# expected overlap of 3 random pairs out of 15 with 3 target pairs = 3 * 3 / 15 / 3 = 0.2
assert abs(r1["topk_overlap"] - 0.2) < 0.06, r1
# 5. load_theta: theta = a / (li + lj - a), longest alignment per pair, self alignments dropped
import tempfile
with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
    fh.write("0\t1\t50\t+\n1\t0\t60\t+\n2\t2\t99\t+\n")
t = E.load_theta(fh.name, np.array([100, 100, 100]))
assert list(t) == [(0, 1)] and abs(t[(0, 1)] - 60 / 140) < 1e-12, t
print("ALL SECONDARY-METRIC TESTS PASSED")
