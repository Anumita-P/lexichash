#!/usr/bin/env python3
"""Batch 37: instrumented LexicHash sketch for the match-length experiment (plan: evaluation/PLAN_batch37_matchlength.md).

  sketch(seq, masks)            the C++ program's lexicographic-first selection (mycode/lexic_hash.cpp, cyclic masks), re-done
                                in numpy so that the selected POSITION is known; check_against_cpp() compares sketch values
  sketch_randhash(seq, keys)    ablation: the 32-mer with the smallest random hash, same candidate starts and end padding
  mutate_with_map(x, ...)       evaluation/error_model.py's mutate(), same random draws, plus a map source position -> copy
                                position (-1 when deleted) and the list of events (kind, source position)
  run_cell(...)                 one (error, substitution share, seed) cell: per pair and mask, anchors homologous or not,
                                match length y, why an anchor was lost, continuation after the first in-prefix event,
                                homopolymer content of the selected 32-mers

Base codes are the C++ program's (A=0, T=1, G=2, C=3). Random sequences are uniform; mutation types are symmetric in
the four bases, so the code order does not matter for the statistics.
"""
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import error_model as M  # noqa: E402

MAX_K, MIN_K = 32, 14
CPP_LETTERS = "ATGC"          # C++ BASE_TO_INT: A=0, T=1, G=2, C=3
P5 = 5 ** np.arange(15, -1, -1, dtype=np.int64)
BLOCKS = np.zeros((32, 4), dtype=np.float32)
for _b in range(4):
    BLOCKS[8 * _b:8 * _b + 8, _b] = 5.0 ** np.arange(7, -1, -1)


def _windows(seq):
    """(n_start, 32) base codes, -1 past the read end; starts 0 .. len-MIN_K-1 as in get_candidate_locs."""
    L = len(seq)
    n = L - MIN_K
    pad = np.concatenate([seq.astype(np.int16), np.full(MAX_K, -1, dtype=np.int16)])
    idx = np.arange(n)[:, None] + np.arange(MAX_K)[None, :]
    return pad[idx]


def sketch(seq, masks):
    """Lexicographic-first selection under each cyclic mask. Returns (positions (H,), selected strings (H, 32), with the
    C++ padding past the read end: pad base = mask ^ 3) and the distinguishing depth d* (bases needed to beat the runner-up)."""
    W = _windows(seq)                                        # (n, 32)
    H = masks.shape[0]
    W8 = W.astype(np.int8)
    R = (W8[None, :, :] - masks[:, None, :].astype(np.int8)) % 4   # rank (b - m) mod 4
    R[:, W8 < 0] = 4                                         # past the end: worse than any base
    # keys in base 5, four blocks of 8 digits (exact in float32: 5^8 < 2^24), combined to two exact int64 keys
    k = R.astype(np.float32) @ BLOCKS                        # (H, n, 4)
    k = np.rint(k).astype(np.int64)
    hi = k[:, :, 0] * 5 ** 8 + k[:, :, 1]
    lo = k[:, :, 2] * 5 ** 8 + k[:, :, 3]
    big = np.iinfo(np.int64).max

    def first_min(hi_, lo_):
        hmin = hi_.min(axis=1, keepdims=True)
        lo2 = np.where(hi_ == hmin, lo_, big)
        lmin = lo2.min(axis=1, keepdims=True)
        return np.argmax((hi_ == hmin) & (lo2 == lmin), axis=1)   # earliest start among ties, as in extend_candidates

    rows = np.arange(H)
    pos = first_min(hi, lo)
    hi2, lo2_ = hi.copy(), lo.copy()
    hi2[rows, pos], lo2_[rows, pos] = big, big
    second = first_min(hi2, lo2_)
    a, b = R[rows, pos], R[rows, second]
    neq = a != b
    depth = np.where(neq.any(axis=1), neq.argmax(axis=1) + 1, MAX_K)
    sel = W[pos]                                             # (H, 32)
    sel = np.where(sel < 0, masks ^ 3, sel)
    return pos, sel.astype(np.int64), depth


def splitmix64(z):
    """The splitmix64 finaliser on a uint64 array: a well-mixed hash of every input bit."""
    with np.errstate(over="ignore"):
        z = z + np.uint64(0x9E3779B97F4A7C15)
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return z ^ (z >> np.uint64(31))


def sketch_randhash(seq, keys):
    """Ablation: per mask h, the start whose 32-mer (padded with 3s past the end) has the smallest splitmix64(x XOR key_h).
    (A first version used the linear hash (x * a + b) mod 2^64, which does not mix low input bits into high output bits.)"""
    W = _windows(seq)
    Wp = np.where(W < 0, 3, W).astype(np.uint64)
    packed = np.zeros(len(W), dtype=np.uint64)
    for j in range(MAX_K):
        packed = packed * np.uint64(4) + Wp[:, j]
    hv = splitmix64(packed[None, :] ^ keys[:, 0][:, None])
    pos = np.argmin(hv, axis=1)
    return pos, Wp[pos].astype(np.int64)


def prefix_len(s1, s2):
    """Shared prefix length (0..32) of two (H, 32) arrays, row by row."""
    neq = s1 != s2
    any_neq = neq.any(axis=1)
    return np.where(any_neq, neq.argmax(axis=1), MAX_K)


def mutate_with_map(x, rate, sub_share, rng, hp_share=0.0):
    """error_model.mutate (same draws, same output) plus a source -> copy position map and the event list."""
    n = len(x)
    n_ev = int(rng.binomial(n, rate))
    if n_ev == 0:
        return x.copy(), np.arange(n), []
    pos = rng.choice(n, size=n_ev, replace=False)
    u = rng.random(n_ev)
    kind = np.where(u < sub_share, 1, np.where(u < sub_share + (1 - sub_share) / 2, 2, 3))
    indel = kind >= 2
    hp = indel & (rng.random(n_ev) < hp_share)
    if hp.any():
        rid, rlen = M.run_info(x)
        members = np.flatnonzero(rlen >= 2)
        if len(members):
            pos[hp] = members[rng.integers(0, len(members), size=int(hp.sum()))]
        else:
            hp[:] = False
    last = {}
    for k, p in zip(np.arange(n_ev), pos):
        last[int(p)] = int(k)
    keep = np.array(sorted(last.values()), dtype=np.int64)
    pos, kind, hp = pos[keep], kind[keep], hp[keep]
    if hp.any():
        rid, rlen = M.run_info(x)
        dele = np.flatnonzero(hp & (kind == 3))
        if len(dele):
            drop = []
            runs = rid[pos[dele]]
            for r in np.unique(runs):
                idx = dele[runs == r]
                allowed = int(rlen[pos[idx[0]]]) - 1
                if len(idx) > allowed:
                    drop.extend(idx[allowed:].tolist())
            if drop:
                msk = np.ones(len(pos), dtype=bool)
                msk[drop] = False
                pos, kind, hp = pos[msk], kind[msk], hp[msk]
    y = x.copy()
    sub = kind == 1
    if sub.any():
        y[pos[sub]] = (x[pos[sub]] + rng.integers(1, 4, size=int(sub.sum()))) % 4
    counts = np.ones(n, dtype=np.int64)
    counts[pos[kind == 3]] = 0
    counts[pos[kind == 2]] = 2
    out = np.repeat(y, counts)
    ins_pos = pos[kind == 2]
    if len(ins_pos):
        ends = np.cumsum(counts)
        second = ends[ins_pos] - 1
        ins_hp = hp[kind == 2]
        extra = np.where(ins_hp, x[ins_pos], rng.integers(0, 4, size=len(ins_pos))).astype(np.uint8)
        out[second] = extra
    starts = np.cumsum(counts) - counts
    hmap = np.where(counts > 0, starts, -1)
    events = [("sub" if k == 1 else "ins" if k == 2 else "del", int(p)) for k, p in zip(kind, pos)]
    return out.astype(np.uint8), hmap, events


def to_cpp(a):
    """error_model codes (A,C,G,T = 0..3) -> C++ codes (A,T,G,C = 0..3)."""
    return np.array([0, 3, 2, 1], dtype=np.int64)[a]


def longest_run(rows):
    """Longest homopolymer run in each row of an (H, 32) array."""
    best = np.ones(len(rows), dtype=np.int64)
    cur = np.ones(len(rows), dtype=np.int64)
    for j in range(1, rows.shape[1]):
        same = rows[:, j] == rows[:, j - 1]
        cur = np.where(same, cur + 1, 1)
        best = np.maximum(best, cur)
    return best


def check_against_cpp(cpp_bin, n_seqs=20, length=2000, n_masks=50, seed=7):
    """Write random sequences and a cyclic mask file, run the C++ program (no reverse complements), and compare its
    sketch values with sketch(). Returns (agreeing values, total values)."""
    import scorer_ablation as A
    rng = np.random.default_rng(seed)
    seqs = [rng.integers(0, 4, size=length) for _ in range(n_seqs)]
    masks = rng.integers(0, 4, size=(n_masks, MAX_K))
    with tempfile.TemporaryDirectory() as wd:
        fa = os.path.join(wd, "r.fasta")
        with open(fa, "w") as fh:
            for i, s in enumerate(seqs):
                fh.write(">r%d\n%s\n" % (i, "".join(CPP_LETTERS[c] for c in s)))
        mf = os.path.join(wd, "masks.txt")
        with open(mf, "w") as fh:
            for m in masks:
                fh.write("".join(str(v) for v in m) + "\n")
        out = os.path.join(wd, "o")
        os.makedirs(out)
        r = subprocess.run([cpp_bin, "--out", out, "--fasta", fa, "--n_hash", str(n_masks), "--alpha", "1", "--n_cpu", "1",
                            "--max_k", "32", "--min_k", "14", "--seed", "1", "--mask_file", mf, "--no_rc"], capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(r.stdout[-500:] + r.stderr[-500:])
        S = A.read_sketches(os.path.join(out, "sketches.txt"))
    agree = 0
    for i, s in enumerate(seqs):
        _, sel, _ = sketch(s, masks)
        packed = np.zeros(n_masks, dtype=np.uint64)
        for j in range(MAX_K):
            packed = packed * np.uint64(4) + sel[:, j].astype(np.uint64)
        agree += int((packed == S[i]).sum())
    return agree, n_seqs * n_masks



def equivalent_anchor(x, yv, hmap, ev_pos, ev_kind, px, py, max_shift=2):
    """C13: True where Y's anchor is X's anchor up to the placement of indels in its leading homopolymer run.

    Both anchors begin with a run of the same base b; after that run, the first non-b base of Y is the copy of the first non-b base of X
    (hmap), the two run lengths differ by at most max_shift, and an insertion or deletion lies in X's run or within 2 bases before it.
    Under these conditions the error model's choice of which copy of b was edited is arbitrary, so the two anchors are the same
    sequence under an equivalent alignment. Substitution-only edits never qualify (no indel), so hom is unchanged there."""
    n, m = len(x), len(yv)
    indel = ev_pos[ev_kind != "sub"] if len(ev_pos) else ev_pos
    out = np.zeros(len(px), dtype=bool)
    for h, (p, q) in enumerate(zip(px, py)):
        b = x[p]
        if yv[q] != b:
            continue
        rx = p
        while rx < n and x[rx] == b:
            rx += 1
        ry = q
        while ry < m and yv[ry] == b:
            ry += 1
        if rx >= n or ry >= m or hmap[rx] != ry or abs((rx - p) - (ry - q)) > max_shift:
            continue
        out[h] = bool(((indel >= p - 2) & (indel <= rx)).any())
    return out


def run_cell(e, sub_share, seed, n_pairs=100, length=2000, n_masks=500, selection="lex", source="random", hp_share=0.0):
    """One cell. Returns a dict of per-cell statistics and the per-(pair, mask) arrays."""
    rng = np.random.default_rng(1000 * seed + int(round(e * 100)) * 10 + int(round(sub_share * 4)))
    masks = rng.integers(0, 4, size=(n_masks, MAX_K))
    keys = rng.integers(0, 2 ** 63, size=(n_masks, 2), dtype=np.uint64) | np.uint64(1)
    rec = {k: [] for k in ("y", "hom", "hom_amb", "cause", "cont", "first_kind", "run_sel", "run_rand", "pos_frac")}
    for _ in range(n_pairs):
        if source == "random":
            x = rng.integers(0, 4, size=length).astype(np.uint8)
        else:                                               # no two equal neighbours
            steps = rng.integers(1, 4, size=length)
            x = (np.cumsum(steps) % 4).astype(np.uint8)
        yv, hmap, events = mutate_with_map(x, e, sub_share, rng, hp_share=hp_share)
        X, Y = to_cpp(x), to_cpp(yv)
        if selection == "lex":
            px, sx, dx = sketch(X, masks)
            py, sy, _ = sketch(Y, masks)
        else:
            px, sx = sketch_randhash(X, keys)
            py, sy = sketch_randhash(Y, keys)
            dx = np.full(n_masks, 12)
        yy = prefix_len(sx, sy)
        hom = hmap[px] == py
        # events in source coordinates: substitution and deletion at p touch base p; an insertion at p sits after base p
        ev_pos = np.array([p for _, p in events], dtype=np.int64) if events else np.zeros(0, dtype=np.int64)
        ev_kind = np.array([k for k, _ in events]) if events else np.zeros(0, dtype="<U3")
        hom_amb = hom | equivalent_anchor(x, yv, hmap, ev_pos, ev_kind, px, py)   # C13, no random draws
        eff = np.where(ev_kind == "ins", ev_pos + 1, ev_pos)          # first source base whose copy follows the event
        cause = np.full(n_masks, "kept", dtype="<U9")
        cont = np.full(n_masks, -1, dtype=np.int64)
        fk = np.full(n_masks, "", dtype="<U3")
        for h in range(n_masks):
            rel = eff - px[h]
            inside = (rel >= 0) & (rel < MAX_K) & ~((ev_kind == "ins") & (rel == 0))
            if not hom[h]:
                hit = inside & (rel < dx[h])
                cause[h] = "hit" if hit.any() else "displaced"
            elif inside.any():
                first = np.argmin(np.where(inside, rel, 99))
                t = rel[first]
                fk[h] = ev_kind[first]
                if yy[h] >= t:
                    cont[h] = yy[h] - t
        rr = rng.integers(0, length - MAX_K, size=n_masks)
        Xw = np.lib.stride_tricks.sliding_window_view(X, MAX_K)
        for k, v in (("y", yy), ("hom", hom), ("hom_amb", hom_amb), ("cause", cause), ("cont", cont), ("first_kind", fk),
                     ("run_sel", longest_run(sx)), ("run_rand", longest_run(Xw[rr])), ("pos_frac", px / length)):
            rec[k].append(v)
    return {k: np.concatenate(v) for k, v in rec.items()}


def bookkeeping(e, sub_share, seed, n=200000, ls=(14, 20, 32)):
    """Share of copy windows of length l that are an unedited, contiguous copy of the source (step 1)."""
    rng = np.random.default_rng(seed)
    x = rng.integers(0, 4, size=n).astype(np.uint8)
    yv, hmap, _ = mutate_with_map(x, e, sub_share, rng)
    # copy position -> source position for copied bases (inserted second copies and deleted bases have none)
    src = np.full(len(yv), -1, dtype=np.int64)
    ok = hmap >= 0
    src[hmap[ok]] = np.flatnonzero(ok)
    same = np.zeros(len(yv), dtype=bool)
    same[src >= 0] = yv[src >= 0] == x[src[src >= 0]]
    out = {}
    for l in ls:
        starts = np.arange(0, len(yv) - l)
        good = []
        for q in rng.choice(starts, size=20000, replace=False):
            s = src[q:q + l]
            good.append(bool(same[q:q + l].all() and (s >= 0).all() and (np.diff(s) == 1).all()))
        out[l] = float(np.mean(good))
    return out


def shifted_probe(e=0.15, sub_share=0.0, seeds=(1, 2), n_pairs=20, length=2000, n_masks=500):
    """U14 probe: for non-homologous anchors that still share y >= 14, where Y's anchor starts relative to X's
    (offset in source coordinates; None if Y's anchor starts on an inserted base) and which events lie within
    2 bases of X's anchor start."""
    import pandas as pd
    rows = []
    for seed in seeds:
        rng = np.random.default_rng(9000 + seed)
        masks = rng.integers(0, 4, size=(n_masks, 32))
        for _ in range(n_pairs):
            x = rng.integers(0, 4, size=length).astype(np.uint8)
            yv, hmap, ev = mutate_with_map(x, e, sub_share, rng)
            X, Y = to_cpp(x), to_cpp(yv)
            px, sx, _ = sketch(X, masks)
            py, sy, _ = sketch(Y, masks)
            yy = prefix_len(sx, sy)
            hom = hmap[px] == py
            inv = np.full(len(yv), -1)
            ok = hmap >= 0
            inv[hmap[ok]] = np.flatnonzero(ok)
            ep = np.array([p for _, p in ev])
            ek = np.array([k for k, _ in ev])
            for h in np.flatnonzero(~hom & (yy >= 14)):
                p, q = px[h], py[h]
                src_y = inv[q]
                near = ek[(ep >= p - 2) & (ep <= p + 2)]
                # placement ambiguity: X's anchor start sits in a run of >= 2 equal bases, or Y's anchor starts on an
                # inserted base that copies a neighbour (the error model's choice of which copy is "edited" is arbitrary)
                start_in_run = bool((p > 0 and x[p - 1] == x[p]) or x[p + 1] == x[p])
                dup = bool(src_y < 0 and ((q > 0 and yv[q - 1] == yv[q]) or (q + 1 < len(yv) and yv[q + 1] == yv[q])))
                rows.append(dict(seed=seed, offset=(src_y - p) if src_y >= 0 else None,
                                 y_start_inserted=bool(src_y < 0), y=int(yy[h]),
                                 events_near_start=",".join(sorted(near)) if len(near) else "",
                                 x_start_in_run=start_in_run, inserted_copies_neighbour=dup))
    return pd.DataFrame(rows)
