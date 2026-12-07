#!/usr/bin/env python3
"""Tests for evaluation/tolerant_match.py (edit-tolerant match length).

  python3 tests/test_tolerant_match.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "evaluation"))
import tolerant_match as T  # noqa: E402


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)
    print("ok:", msg)


def pack(bases):
    v = 0
    for b in bases:
        v = v * 4 + int(b)
    return np.uint64(v)


def y_tol(a, b, mr=4):
    return int(T.tolerant_y(a[None, None, :], b[None, None, :], mr)[0, 0])


def exact(a, b):
    return int(T._exact(a[None, None, :], b[None, None, :])[0, 0])


rng = np.random.default_rng(1)
a = rng.integers(0, 4, 32).astype(np.uint8)

# decoding is the inverse of packing
S = np.array([[pack(a), pack(a[::-1])]], dtype=np.uint64)
D = T.decode_sketches(S)
check(np.array_equal(D[0, 0], a) and np.array_equal(D[0, 1], a[::-1]), "decode_sketches inverts the 2-bit packing, first base first")

check(y_tol(a, a) == 32 and exact(a, a) == 32, "identical sketches: 32")

# substitution at position 10
b = a.copy()
b[10] = (b[10] + 1) % 4
check(exact(a, b) == 10, "exact prefix stops at the substitution (10)")
check(y_tol(a, b) == 31, "tolerant length after one substitution at 10: 10 + 21 = 31 (got %d)" % y_tol(a, b))

# insertion in b after position 10: b = a[:10] + [x] + a[10:31]
x = (a[10] + 2) % 4
b = np.concatenate([a[:10], [x], a[10:31]]).astype(np.uint8)
check(exact(a, b) == 10, "exact prefix stops at the insertion")
check(y_tol(a, b) >= 10 + 20, "tolerant length after one inserted base: at least 30 (got %d)" % y_tol(a, b))

# deletion in b: b = a[:10] + a[11:] + [pad]
b = np.concatenate([a[:10], a[11:], [0]]).astype(np.uint8)
check(y_tol(a, b) >= 10 + 20, "tolerant length after one deleted base: at least 30 (got %d)" % y_tol(a, b))

# two errors: second error stops the extension
b = a.copy()
b[10] = (b[10] + 1) % 4
b[20] = (b[20] + 1) % 4
check(y_tol(a, b) == 10 + 9, "two substitutions at 10 and 20: 10 + 9 = 19 (got %d)" % y_tol(a, b))

# short extension below min_run is ignored, min_run = 0 accepts it
b = a.copy()
b[10] = (b[10] + 1) % 4
b[13] = (b[13] + 1) % 4
check(y_tol(a, b, 4) == 10 and y_tol(a, b, 0) == 12, "run of 2 after the edit: ignored with min_run 4 (10), counted with min_run 0 (12)")

# tolerant never below exact; unrelated pairs gain little
A_ = rng.integers(0, 4, (2000, 8, 32)).astype(np.uint8)
B_ = rng.integers(0, 4, (2000, 8, 32)).astype(np.uint8)
e = T._exact(A_, B_)
t = T.tolerant_y(A_, B_, 4)
check(bool((t >= e).all()), "tolerant length is never below the exact prefix length")
check(float((t - e).mean()) < 0.5, "unrelated random sketches gain %.3f bases on average with min_run 4" % float((t - e).mean()))
t0 = T.tolerant_y(A_, B_, 0)
check(float((t0 - e).mean()) > float((t - e).mean()), "min_run 0 gains more by chance than min_run 4 (%.3f vs %.3f)" % (float((t0 - e).mean()), float((t - e).mean())))
print("ALL PASS")
