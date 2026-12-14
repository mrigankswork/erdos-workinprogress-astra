"""Finite checks for 1095.md. Python 3.11+, standard library, no network."""
from fractions import Fraction as Q
import itertools as it
from math import prod, comb, log, pi, gcd
from decimal import Decimal as D, getcontext


def check_projection(q, w):
    r = len(q)
    D0 = prod(1-u for u in q)
    vectors = list(it.product((0, 1), repeat=r))
    mass = lambda v: prod(u if b else 1-u for u, b in zip(q, v))
    for d in range(sum(w)+1):
        ok = [s for s in vectors if sum(a*b for a, b in zip(w, s)) <= d]
        tail = 1 - sum(mass(s) for s in ok)
        assert tail < 1
        p2 = err = lower = upper = Q(0)
        for b in vectors:
            f = int(sum(b) == 0)
            p = sum(prod(u-x if h else 1-u for x, h, u in zip(b, s, q)) for s in ok)
            l, v = (1-sum(b))*p*p, (p/(1-tail))**2
            assert l <= f <= v
            if f:
                assert p == 1-tail
            p2 += p*p*mass(b)
            err += (f-p)**2*mass(b)
            lower += l*mass(b)
            upper += v*mass(b)
        assert p2 == D0*(1-tail)
        assert err == D0*tail
        assert lower >= D0*(1-(r+1)*tail)
        assert upper == D0/(1-tail)
    return len(vectors)*(1+sum(w))


def primes(k):
    table = bytearray([1])*(k+1)
    for n in range(2, k+1):
        if table[n]:
            yield n
            if n*n <= k:
                table[n*n::n] = bytes((k-n*n)//n+1)


def check_digits():
    total = 0
    for k in range(2, 9):
        ps = list(primes(k))
        coords = []
        for p in ps:
            a = k
            z = 1
            while a:
                coords.append((p, z, a % p))
                a //= p
                z *= p
        m = prod(p for p, _, _ in coords)
        density = prod(Q(p-u, p) for p, _, u in coords)
        hits = 0
        for n in range(k, k+m):
            val = all((n//z) % p >= u for p, z, u in coords)
            assert val == (gcd(comb(n, k), prod(ps)) == 1)
            hits += val
        assert Q(hits, m) == density
        total += m
    return total


def check_smoothing():
    # Compare many steps to the uniform measure for every allowed modulus.
    q = 23
    for m in range(1, q+1):
        a = [int(i == 0) for i in range(m)]
        for z in range(1, 9):
            a = [sum(a[(i-j) % m] for j in range(2*q)) for i in range(m)]
            t = (2*q)**z
            assert sum(a) == t
            assert 2**z * sum(abs(v*m-t) for v in a) <= t*m
    return q*8


def check_constant():
    # Sum the elementary series, independently bounding the leftover by
    # 1/[4(N+3/2)] <= tail <= 1/(4N), using integration in j.
    getcontext().prec = 42
    N = 3000
    saved = sum(1/D(j)-2*(1+1/D(2*j)).ln() for j in range(1,N+1))
    lo = 1-saved-1/D(4*N)
    hi = 1-saved-1/D(4*N+6)
    b = 1-.5772156649015328606+log(4/pi)
    assert float(lo) < b < float(hi)
    return b, lo, hi


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the tests execute")
    vectors = 0
    for q,w in [([Q(0),Q(1,3),Q(2,5),Q(1,5),Q(1,7)],[1,2,1,2,2]),
                ([Q(1,2),Q(4,5),Q(1,9),Q(3,11)],[2,1,3,1]),
                ([Q(1,2)]*5,[1,1,1,1,1])]:
        vectors += check_projection(q, w)
    print("Exact projection vector/cutoff pairs:", vectors)
    print("Exact digit-vs-binomial tests:", check_digits())
    print("Exact smoothing modulus/step pairs:", check_smoothing())
    beta, lo, hi = check_constant()
    print("Series interval with analytic tail (display rounded; Decimal arithmetic):")
    print(lo, hi, "gamma expression:", beta)
    for k in [1000,10000,100000,1000000]:
        v = sum(log(p)*min(1, 2*(k%p)/p) for p in primes(k)) / k
        print("Main prime sum over k:", k, round(v, 8))
    print("PASS. Finite tests do not replace the proof.")


if __name__ == '__main__':
    main()

