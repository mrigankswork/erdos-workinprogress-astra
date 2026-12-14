import csv, sys, math, random
def vpfact(n,p):
    v=0
    while n:
        n//=p; v+=n
    return v
def bads(n,k):
    b=math.comb(n,k)
    return [j for j in range(k) if b%(n-j)]
def by_prime(n,k):
    s=set()
    for p in range(2,k+1):
        if any(p%d==0 for d in range(2,math.isqrt(p)+1)):continue
        d=vpfact(n,p)-vpfact(n-k,p)-vpfact(k,p)
        q=p**(d+1)
        s.update(range(n%q,k,q))
    return sorted(s)
rng=random.Random(1063)
for _ in range(3000):
    k=rng.randrange(2,151);n=rng.randrange(2*k,10**20)
    assert by_prime(n,k)==bads(n,k)
for path in sys.argv[1:]:
    count=0
    for k,n,e,checks in csv.reader(open(path)):
        if n=='NA':continue
        k,n,e=map(int,(k,n,e))
        assert n>=2*k and bads(n,k)==[e] and e==n%k
        if k<=16:
            assert all(len(bads(m,k))!=1 for m in range(2*k,n))
        count+=1
    print(path, 'exact witness checks',count)
print('3000 independent Legendre/direct-binomial comparisons passed')
