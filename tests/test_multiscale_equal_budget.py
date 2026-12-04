#!/usr/bin/env python3
"""Tests for the configuration arithmetic of evaluation/multiscale_equal_budget.py (no C++ program needed).

  python3 tests/test_multiscale_equal_budget.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "evaluation"))
import multiscale_equal_budget as M  # noqa: E402


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)
    print("ok:", msg)


def main():
    check(all(sum(c for c, _ in g) == M.H for g in M.CONFIGS.values()), "every configuration spends exactly %d masks" % M.H)
    # one pair, 500 masks: 3 masks match 32 bases, 47 match 20, the rest match 5
    y = np.full((1, M.H), 5, dtype=np.uint8)
    y[0, :47] = 20
    y[0, :3] = 32
    s32 = M.scores(y, M.CONFIGS["single K=32"])
    check(s32["maxy"][0] == 32, "single K=32 max y")
    s16 = M.scores(y, M.CONFIGS["single K=16"])
    check(s16["maxy"][0] == 16, "single K=16 caps the match length at 16")
    check(abs(s16["mean100"][0] - (47 * 1.0 + 53 * 5 / 16) / 100) < 1e-6, "single K=16 mean of the top 100 of y/16")
    # a mix: masks 0-249 at K=32, masks 250-499 at K=16. Masks 0-46 hold the 20s (3 of them 32).
    mix = M.scores(y, M.CONFIGS["250@32+250@16"])
    check(mix["maxy"][0] == 32, "mix keeps the longest capped length")
    top = sorted([32 / 32] * 3 + [20 / 32] * 44 + [5 / 32] * 203 + [5 / 16] * 250, reverse=True)[:M.TOPK]
    check(abs(mix["mean100"][0] - np.mean(top)) < 1e-6, "mix: mean of the top 100 of y/K, each mask divided by its own K")
    w = (1 - M.DECAY) ** np.arange(M.TOPK)
    check(abs(mix["expdecay"][0] - (np.array(top) @ w)) < 1e-4, "mix: exp-decay of y/K")
    check("mean100_raw" in mix and "mean100_raw" not in s32, "raw mean only for mixes")
    # capping can only lower or keep a match length, never raise it
    rng = np.random.default_rng(0)
    Y = rng.integers(0, 33, size=(50, M.H)).astype(np.uint8)
    check(np.all(M.scores(Y, M.CONFIGS["single K=16"])["maxy"] <= M.scores(Y, M.CONFIGS["single K=32"])["maxy"]), "capping never raises max y")
    print("ALL PASS")


if __name__ == "__main__":
    main()
