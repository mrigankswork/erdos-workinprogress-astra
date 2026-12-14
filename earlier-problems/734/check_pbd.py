#!/usr/bin/env python3
"""Verify a nontrivial PBD on vertices 0..n-1 from {"n":...,"blocks":[...]}."""
import argparse
import json
from collections import Counter, defaultdict
from functools import lru_cache
from math import sqrt

import numpy as np


@lru_cache(maxsize=None)
def triangle(k):
    return np.triu_indices(k, 1)


def verify(n, blocks):
    if not isinstance(n, int) or n < 3:
        raise ValueError("n must be an integer >= 3")
    groups = defaultdict(list)
    for block in blocks:
        b = sorted(block)
        if not (2 <= len(b) < n) or len(set(b)) != len(b):
            raise ValueError("improper block or repeated vertex")
        if any(not isinstance(x, (int, np.integer)) or x < 0 or x >= n for x in b):
            raise ValueError("invalid vertex")
        groups[len(b)].append(b)
    if sum(k * (k - 1) // 2 * len(g) for k, g in groups.items()) != n * (n - 1) // 2:
        raise ValueError("total pair count is incorrect")
    seen = np.zeros(n * (n - 1) // 2, dtype=np.bool_)
    for k, bs in groups.items():
        a = np.asarray(bs, dtype=np.int64)
        i, j = triangle(k)
        u, v = a[:, i], a[:, j]
        index = (u * (2 * n - u - 1) // 2 + v - u - 1).ravel()
        seen[index] = True
    if not np.all(seen):
        raise ValueError("at least one pair is missing; total count implies repetition")
    counts = Counter({k: len(bs) for k, bs in groups.items()})
    maximum = max(counts.values())
    return {"n": n, "blocks": sum(counts.values()), "max_frequency": maximum,
            "ratio": maximum / sqrt(n), "size_counts": dict(sorted(counts.items()))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file")
    args = p.parse_args()
    with open(args.file) as f:
        doc = json.load(f)
    print(json.dumps(verify(doc["n"], doc["blocks"]), indent=2))


if __name__ == "__main__":
    main()
