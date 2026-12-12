#!/usr/bin/env python3
"""A small, controlled read-error model for the batch 31 experiments.

Every base of the original sequence is hit by an error event independently with probability `rate`. An event is
a substitution with probability `sub_share`, otherwise an insertion or a deletion (half each). A fraction `hp_share`
of the indel events are *homopolymer run-length errors*: the event is placed inside a homopolymer run (length >= 2),
an insertion repeats the base, a deletion removes one base of the run and never the last base of a run. With
hp_share = 1 and sub_share = 0 every error is a run-length error, so collapsing homopolymers (evaluation/reduce_reads.py,
"hpc") removes all of them. hp_share = 0 places every indel uniformly, so compression cannot remove them.

This is deliberately simpler than PBSIM3 or NanoSim: it is the only way to set the substitution share and the
homopolymer share independently. Absolute AUPRC values are therefore not comparable with the PBSIM3 sets.

Usage as a module:
    from error_model import mutate
    y = mutate(x, rate=0.1, sub_share=0.2, hp_share=0.5, rng=np.random.default_rng(1))
x and y are uint8 arrays with values 0..3 (A, C, G, T); BASES = "ACGT".
"""
import numpy as np

BASES = "ACGT"
_LUT = np.zeros(256, dtype=np.uint8)
for _i, _c in enumerate(BASES):
    _LUT[ord(_c)] = _i


def encode(s):
    """str -> uint8 array 0..3 (any other character, e.g. N, becomes A)."""
    return _LUT[np.frombuffer(s.encode(), dtype=np.uint8)]


def decode(a):
    return np.frombuffer(BASES.encode(), dtype=np.uint8)[a].tobytes().decode()


def run_info(x):
    """(run_id per position, run length per position) of the homopolymer runs of x."""
    if len(x) == 0:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    start = np.concatenate(([True], x[1:] != x[:-1]))
    rid = np.cumsum(start) - 1
    lens = np.bincount(rid)
    return rid, lens[rid]


def mutate(x, rate, sub_share, rng, hp_share=0.0):
    """Mutate x (uint8 array 0..3). Returns the new uint8 array."""
    n = len(x)
    n_ev = int(rng.binomial(n, rate))
    if n_ev == 0:
        return x.copy()
    pos = rng.choice(n, size=n_ev, replace=False)
    u = rng.random(n_ev)
    kind = np.where(u < sub_share, 1, np.where(u < sub_share + (1 - sub_share) / 2, 2, 3))  # 1 sub, 2 ins, 3 del
    indel = kind >= 2
    hp = indel & (rng.random(n_ev) < hp_share)
    if hp.any():
        rid, rlen = run_info(x)
        members = np.flatnonzero(rlen >= 2)
        if len(members):
            pos[hp] = members[rng.integers(0, len(members), size=int(hp.sum()))]
        else:
            hp[:] = False
    # one event per position (an event drawn later at the same position wins)
    order = np.arange(n_ev)
    last = {}
    for k, p in zip(order, pos):
        last[int(p)] = int(k)
    keep = np.array(sorted(last.values()), dtype=np.int64)
    pos, kind, hp = pos[keep], kind[keep], hp[keep]
    # never delete every base of a homopolymer run with a run-length deletion
    if hp.any():
        rid, rlen = run_info(x)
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
        y[pos[sub]] = (x[pos[sub]] + rng.integers(1, 4, size=int(sub.sum()))) % 4  # a different base
    counts = np.ones(n, dtype=np.int64)
    counts[pos[kind == 3]] = 0
    counts[pos[kind == 2]] = 2
    out = np.repeat(y, counts)
    ins_pos = pos[kind == 2]
    if len(ins_pos):
        # position of the second copy of each inserted base in the output
        ends = np.cumsum(counts)
        second = ends[ins_pos] - 1
        ins_hp = hp[kind == 2]
        extra = np.where(ins_hp, x[ins_pos], rng.integers(0, 4, size=len(ins_pos))).astype(np.uint8)
        out[second] = extra
    return out.astype(np.uint8)


def random_sequence(n, rng, gc=0.5):
    p = np.array([(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2])
    return rng.choice(4, size=n, p=p).astype(np.uint8)
