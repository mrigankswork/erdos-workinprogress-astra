#!/usr/bin/env python3
"""Independently verify witnesses, and audit completeness below a small cutoff."""
import csv
import sys
from collections import Counter
from math import factorial, isqrt

def factor(n):
    fs, p = [], 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            fs.append(p)
        else:
            p = 3 if p == 2 else p + 2
    if n > 1:
        fs.append(n)
    return fs

path = sys.argv[1]
limit = int(sys.argv[2])
audit = int(sys.argv[3]) if len(sys.argv) > 3 else 100000
assert 4 < audit <= limit
hist, verified, prior = Counter(), {}, 0
with open(path, newline="") as f:
    for row in csv.DictReader(f):
        u, n, omega = map(int, (row["u"], row["n"], row["Omega"]))
        ps = factor(u)
        assert 4 <= u < limit and u > prior
        assert len(ps) == omega >= 2 and 1 <= n < ps[0]
        assert (factorial(n) + 1) % u == 0
        # Recompute and check that the reported witness is the first.
        residue = 1
        for k in range(1, n):
            residue = residue*k % u
            assert residue != u-1
        hist[omega] += 1
        verified[u] = n
        prior = u

# Exact factorials and the universal sqrt(u) witness bound, independent
# of the C sieve and its smallest-prime-factor early exit.
fact_plus_1 = [factorial(n)+1 for n in range(isqrt(audit-1))]
expect = {}
for u in range(4, audit):
    if len(factor(u)) < 2:
        continue
    for n in range(1, isqrt(u)):
        if fact_plus_1[n] % u == 0:
            expect[u] = n
            break
assert expect == {u:n for u,n in verified.items() if u < audit}
print("Total", len(verified), "Omega histogram", dict(sorted(hist.items())))
for bound in (100000, 1000000, 10000000, 20000000, 100000000, 200000000, limit):
    if bound <= limit:
        print(bound, sum(u < bound for u in verified))
print("Independent completeness cutoff:", audit)
