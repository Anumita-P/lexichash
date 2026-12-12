#!/usr/bin/env python3
"""Test for scorer_ablation.operating_points (precision at 80% recall, recall at 90% precision).

  python3 tests/test_operating_points.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "evaluation"))
import scorer_ablation as A  # noqa: E402


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)
    print("ok:", msg)


# perfect ranking: 10 true pairs scored 10..1, 90 negatives scored 0 (not scored)
y = np.r_[np.ones(10), np.zeros(90)].astype(int)
s = np.r_[np.arange(10, 0, -1), np.zeros(90)].astype(float)
p, r = A.operating_points(s, y)
check(p == 1.0 and r == 1.0, "perfect ranking gives precision 1 at 80%% recall and recall 1 at 90%% precision (%.2f, %.2f)" % (p, r))

# 10 true, 10 false scored above them in blocks: 8 true first, then 10 false, then 2 true
s = np.r_[np.arange(100, 92, -1), np.full(2, 50.0), np.full(10, 60.0), np.zeros(80)]
y = np.r_[np.ones(8), np.ones(2), np.zeros(10), np.zeros(80)].astype(int)
# order of scores: 8 true (100..93), 10 false at 60, 2 true at 50
p, r = A.operating_points(s, y)
check(abs(p - 8 / 8) < 1e-9, "80%% recall is reached after the first 8 true pairs: precision %.3f" % p)
check(abs(r - 0.8) < 1e-9, "recall at 90%% precision is 0.8 (the 10 false pairs break it): %.3f" % r)

# ties: all 20 scored pairs have the same score -> only one cut-off exists, precision 10/20, recall 1
s = np.r_[np.full(20, 5.0), np.zeros(80)]
y = np.r_[np.ones(10), np.zeros(10), np.zeros(80)].astype(int)
p, r = A.operating_points(s, y)
check(abs(p - 0.5) < 1e-9 and r == 0.0, "one big tie block: precision 0.5 at 80%% recall, no 90%% precision point (%.2f, %.2f)" % (p, r))

# recall limited by unscored true pairs
s = np.r_[np.arange(5, 0, -1), np.zeros(95)].astype(float)
y = np.r_[np.ones(5), np.zeros(45), np.ones(5), np.zeros(45)].astype(int)
p, r = A.operating_points(s, y)
check(p == 0.0 and abs(r - 0.5) < 1e-9, "only half of the true pairs are scored: 80%% recall unreachable (precision 0), recall at 90% precision 0.5")
print("ALL PASS")
