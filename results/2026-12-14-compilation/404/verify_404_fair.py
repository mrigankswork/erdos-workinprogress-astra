"""Exact small-row arithmetic for the fair-bit dimension addendum."""
from math import isqrt

count = 0
for p in range(3, 257, 2):
    if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
        continue
    q = p * p
    hist = [1] + [0] * (q - 1)
    x = 1
    for i in range(p):
        hist = [u + v for u, v in zip(hist, hist[-x:] + hist[:-x])]
        x = x * (1 - p + i) % q
    assert sum(hist) == 2**p
    collision_numerator = sum(u*u for u in hist)
    assert collision_numerator ** (p-1) * p**p < 4 ** (p*(p-1)), p
    count += 1
print("passed", count, "odd primes below 257")
