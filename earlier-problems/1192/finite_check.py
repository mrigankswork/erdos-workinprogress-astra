#!/usr/bin/env python3
"""Exact finite checks and illustrative covers. Requires Python 3 + NumPy."""
import argparse
import json
import math
import random

import numpy as np


def encode(points, p):
    return (points[..., 0]*p + points[..., 1])*p + points[..., 2]


def triple_counts(points, p, last=None):
    """Each tuple ordered; repetitions allowed; last may differ from first two."""
    if last is None:
        last = points
    double = (points[:, None, :] + points[None, :, :]).reshape(-1, 3)
    out = np.zeros(p**3, dtype=np.int64)
    for c in last:
        labels = encode((double+c) % p, p)
        out += np.bincount(labels, minlength=p**3)
    return out.reshape([p]*3)


def one(p):
    assert p > 13 and all(p%d for d in range(2, math.isqrt(p)+1))
    rng = random.Random(p)
    t = np.arange(p, dtype=np.int64)
    curve = np.column_stack([t, t*t % p, t*t*t % p])
    direct_pure = triple_counts(curve, p)
    direct_mixed = triple_counts(curve, p, (-curve) % p)
    squares = np.zeros(p, dtype=np.bool_)
    squares[t*t % p] = True
    x, y, z = np.ogrid[:p, :p, :p]
    # Test the normalized signed-discriminant formulas against direct triples.
    y0 = (y - x*x*pow(3,-1,p)) % p
    z0 = (z - x*y + 2*x*x*x*pow(9,-1,p)) % p
    raw_disc = (y0**3*pow(2,-1,p) - 3*z0*z0) % p
    assert not np.any((direct_pure > 0) & ~squares[raw_disc])
    w = (y-x*x) % p
    h = ((z+2*x**3-3*x*y)**2 + 9*pow(2,-1,p)*w**3) % p
    assert np.all((w==0) | ((direct_mixed > 0) == squares[h]))
    # Negative sign cases follow by array negation in all three coordinates.
    ix = np.ix_((-t)%p, (-t)%p, (-t)%p)
    assert np.array_equal(direct_mixed[ix],
                          triple_counts((-curve)%p,p,curve))
    assert np.array_equal(direct_pure[ix],triple_counts((-curve)%p,p))
    unshifted_missed = int(np.count_nonzero(~((direct_pure+direct_pure[ix]
                                                  +direct_mixed+direct_mixed[ix])>0)))
    shifts = [1, 3, 9]
    pair_sums = {(a+b)%p for a in shifts for b in shifts}
    assert len(pair_sums)==6
    pair_mask = np.zeros([p]*3,dtype=np.bool_)
    axes=(0,1,2)
    for d in pair_sums:
        pair_mask |= np.roll(direct_mixed > 0,(0,0,d),axes)
    remaining = np.ones_like(pair_mask)
    chosen = []
    while np.any(remaining):
        candidates = [tuple(rng.randrange(p) for _ in axes) for _ in range(32)]
        saved = None
        for step in candidates:
            trial = remaining & ~np.roll(pair_mask,step,axes)
            count = int(np.count_nonzero(trial))
            if saved is None or count < saved[0]:
                saved=(count,step,trial)
            if count==0:
                break
        assert saved is not None and saved[0] < np.count_nonzero(remaining)
        chosen.append(saved[1])
        remaining=saved[2]
    B=np.unique(np.concatenate([*((curve+[0,0,a])%p for a in shifts),
                                *((-curve+v)%p for v in chosen)]),axis=0)
    direct=triple_counts(B,p)
    assert np.all(direct > 0) and int(direct.sum())==len(B)**3
    return {"prime":p,"positive_vertical_shifts":shifts,
            "negative_shifts":chosen,"size":len(B),
            "unshifted_signed_pair_missed":unshifted_missed,
            "min_ordered_triples":int(direct.min()),
            "max_ordered_triples":int(direct.max()),
            "energy":int(np.sum(direct*direct))}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("primes",type=int,nargs="*",
                        default=[17,19,23,29,31,37,41,43,47,53,59,61,67,71])
    args=parser.parse_args()
    print(json.dumps([one(p) for p in args.primes],indent=2))
