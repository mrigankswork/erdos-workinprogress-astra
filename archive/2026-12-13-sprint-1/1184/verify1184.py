"""Finite algebra checks for 1184.md. No claim to verify RH or analytic inputs."""
from itertools import combinations
from math import prod, factorial, log
from collections import Counter
from fractions import Fraction as Q


def partitions(j):
    if j == 0:
        yield ()
        return
    for pi in partitions(j-1):
        yield pi + ((j,),)
        for i in range(len(pi)):
            yield pi[:i] + (pi[i]+(j,),) + pi[i+1:]


def test_partitions(n=4000):
    # Compute coefficients in the displayed set partition formula.
    # For a block size r its multiplicative measure has masses w_p^r at p^r.
    ps = [2,3,5,7,11,13,17]
    weights = [Q(1,2),Q(2,3),Q(1,5),Q(3,7),Q(4,11),Q(7,13),Q(1)]
    J = 5
    assert prod(ps[:J+1]) > n
    total = [Q(0)]*(n+1)
    exact = [Q(0)]*(n+1)
    checks = 0
    for j in range(J+1):
        mix = Counter()
        for pi in partitions(j):
            lengths = tuple(sorted(map(len, pi)))
            mix[lengths] += prod((-1)**(r-1)*factorial(r-1) for r in lengths)
        for lengths,c in mix.items():
            mass = {1:Q(c*(-1)**j,factorial(j))}
            for r in lengths:
                nxt = Counter()
                for v,b in mass.items():
                    for p,w in zip(ps,weights):
                        u = v*(p**r)
                        if u <= n:
                            nxt[u] += b*w**r
                mass = nxt
            for v,b in mass.items():
                for m in range(v,n+1,v):
                    total[m] += b
        for choice in combinations(range(len(ps)),j):
            v = prod(ps[i] for i in choice)
            for m in range(v,n+1,v):
                exact[m] += (-1)**j*prod(weights[i] for i in choice)
        assert total == exact
        checks += n
    for m in range(1,n+1):
        assert total[m] == prod(1-w for p,w in zip(ps,weights) if m%p == 0)
    return checks


def test_brackets():
    nmax = 4000
    prime_factors = [[] for _ in range(nmax+1)]
    for p in range(2,nmax+1):
        if not prime_factors[p]:
            for j in range(p,nmax+1,p):
                prime_factors[j].append(p)
    tests = 0
    for y in (4,7,12,50,79,127):
        cuts = {
            p:(min(1,max(0,Q(p-(y-2),2))),min(1,max(0,Q(p-(y+2),2))))
            for p in range(2,nmax+1) if len(prime_factors[p]) == 1
        }
        for m in range(1,nmax+1):
            fac = prime_factors[m]
            lower = prod(1-cuts[p][0] for p in fac)
            upper = prod(1-cuts[p][1] for p in fac)
            for k in range(y,y+3):
                assert lower <= int(max(fac,default=1) <= k) <= upper
                tests += 1
    return tests


def simplex(j,t):
    if j == 0:
        return 1
    if t <= j:
        return 0.
    if j == 1:
        return log(t)
    # Integrate an independent simplex recursion with composite Simpson.
    steps = 160
    h = (t-j)/steps
    integrand = lambda x: simplex(j-1,t-x)/x
    acc = integrand(1) + integrand(t-j+1)
    for i in range(1,steps):
        acc += (4 if i%2 else 2)*integrand(1+i*h)
    return acc*h/3


def test_dickman():
    # Solve the delay differential equation independently by the trapezoid rule.
    den = 100000
    vals = [1.]*(den+1)
    for i in range(den+1,4*den+1):
        vals.append(vals[-1] - (vals[i-den-1]/(i-1)+vals[i-den]/i)/2)
    err = 0.
    for i in range(4,17):
        t = i/4
        via_simplex = sum((-1)**j * simplex(j,t)/factorial(j) for j in range(5))
        err = max(err, abs(via_simplex-vals[i*den//4]))
    assert err < 1.e-8
    return err


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so the tests execute")
    print("Exact weighted inclusion-exclusion checks (per truncation):",test_partitions())
    print("Exact prime cutoff brackets, including shifted thresholds:",test_brackets())
    print("Largest numerical discrepancy of two Dickman evaluations on 13 points:",test_dickman())
    print("PASS. Finite identities and numerical consistency only, not an analytic proof.")

