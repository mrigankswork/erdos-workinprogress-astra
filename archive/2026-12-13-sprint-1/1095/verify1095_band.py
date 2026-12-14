"""Check the simultaneous Lucas reduction and the forced prime powers."""
from math import comb, gcd, lcm, prod

def prime(p):
    return all(p%d for d in range(2,p))

def checks():
    tested = forced = 0
    for K in range(2,31):
        ps = [p for p in range(2,K+1) if prime(p)]
        radical = prod(ps)
        for A in range(1,K+1):
            thresholds = []
            for p in ps:
                power = 1
                while power <= K:
                    highest = max((t//power)%p for t in range(A,K+1))
                    thresholds.append((p,power,highest))
                    if power == 1:
                        xx = (p-1 if A < K//p*p else K%p)
                        assert xx == highest
                    if A <= (K+1)//2 and power*p <= K:
                        assert highest == p-1
                        forced += 1
                    power *= p
            for n in range(K+2,K+1003):
                actual = all(gcd(comb(n,t),radical)==1 for t in range(A,K+1))
                digits = all((n//power)%p >= h for p,power,h in thresholds)
                assert actual == digits
                if actual and A <= (K+1)//2:
                    assert (n+1)%lcm(*range(1,K+1)) == 0
                tested += 1
    print("Exact common-binomial comparisons:",tested)
    print("Forced low digit tests:",forced)
    print("PASS. These finite checks do not certify an asymptotic bound.")

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    checks()
