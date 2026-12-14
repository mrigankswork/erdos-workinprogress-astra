import sys
from math import isqrt
from itertools import islice
N=int(sys.argv[1]) if len(sys.argv)>1 else 93
PS=[p for p in range(3,N+1,2) if all(p%d for d in range(3,isqrt(p)+1,2))]
# Use half-coordinates throughout and an independently implemented integer mask recursion.
def viol(tup):
    for p in PS:
        if p>len(tup): break
        if len({x%p for x in tup})==p: yield p
def greedy(N):
    g=[]; z=0
    while len(g)<N:
        if next(viol(g+[z]),0)==0:g.append(z)
        z+=1
    return g

g=greedy(N); lower=0; upper_g=0
for k in range(1,N+1):
    upper_g+=g[k-1]
    best=upper_g
    mx=best-lower
    mask={}
    for p in PS:
        if p>k:break
        mask[p]=[sum(1<<t for t in range(j,mx+1,p)) for j in range(p)]
    # Previously achieved greedy incumbent is feasible. Search only for strict improvements.
    seen=set()
    def rec(domain):
        global best
        if domain in seen:return
        seen.add(domain)
        if domain.bit_count()<k:return
        tup=[]; bit=domain; s=0
        for _ in range(k):
            x=bit&-bit; bit^=x
            v=x.bit_length()-1
            s+=v;tup.append(v)
        if s>=best:return
        p=next(viol(tup),0)
        if p:
            for r in range(p-1,0,-1):rec(domain & ~mask[p][r])
        else:best=s
    rec((1<<(mx+1))-1)
    lower=best
    print(k,2*best,2*upper_g,flush=True)
