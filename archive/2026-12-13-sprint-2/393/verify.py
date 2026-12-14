#!/usr/bin/env python3
"""Pure integer certificate checker. Python >=3.10, standard library only.
Usage: python3 verify.py samples.jsonl extension.jsonl > verified.csv
Only the final bounded-width witnesses and proof trees are trusted as inputs;
the verifier computes and checks every other mathematical fact itself.
"""
import functools
import json
import math
import sys

def demand(valid,why):
    if not valid:raise ValueError(why)

def iroot(z,t):
    if t==2:return math.isqrt(z)
    # Start from a convenient power-of-two multiple approximating the root.
    # Correct up or down by exact bracketing if needed. Acceptance is exact.
    power=(z.bit_length()-1)//t
    shift=max(0,power-42)
    y=int(math.exp2(math.log2(z)/t-shift) if hasattr(math,'exp2') else 2**(math.log2(z)/t-shift))<<shift
    if y**t<=z<(y+1)**t:return y
    low,high=1<<power,2<<power
    while high-low>1:
        v=(low+high)//2
        if v**t<=z:low=v
        else:high=v
    return low

def v(z,p):
    e=0
    while z%p==0:
        z//=p
        e+=1
    return e

def starts(N,W):
    """Compute a superset of every possible minimum factor for width <= W."""
    needed=v(N,2)
    candidates=set()
    total_groups=eliminated=0
    # No use of solver's interval union or solver's n-3 width in this pass.
    for t in range(2,W+2):
        r=iroot(N,t)
        demand(r**t<=N<(r+1)**t,('root',t))
        first=max(2,r-W)
        step=1+W//3
        for l in range(first,r+1,step):
            h=min(r,l+step-1)
            total_groups+=1
            # Every possible factor lies in [l,h+W]. Bound the number of
            # multiples of each 2**j in any single window of length W+1.
            u=0
            q=2
            while (h+W)//q>(l-1)//q:
                u+=1+W//q
                q*=2
            # Every candidate window includes [h,l+W]. Non-divisors of
            # N cannot be selected, so their valuations can be deducted.
            if u>=needed:
                for b in range(h+(h%2),l+W+1,2):
                    if N%b:
                        u-=v(b,2)
                        if u<needed:break
            if u<needed:
                eliminated+=1
            else:
                candidates.update(range(l,h+1))
    return candidates,total_groups,eliminated

def excludes(Q,items,proof,primes,count):
    demand(Q>1,'empty subset is a solution')
    items=[y for y in items if Q%y==0]
    if proof=='div':
        demand(math.prod(items)%Q!=0,'divisibility rejection failed')
        count[0]+=1
        return
    demand(type(proof)==dict,'missing exclusion proof')
    if set(proof)=={'weights'}:
        pairs=proof['weights']
        demand(all(p in primes and type(k)==int for p,k in pairs),'invalid prime or weight')
        def weight(t):
            return sum(k*v(t,p) for p,k in pairs)
        demand(weight(Q)>sum(max(0,weight(y)) for y in items),'separating inequality failed')
        count[1]+=1
        return
    demand(set(proof)=={'split','in','out'},'invalid branch record')
    y=proof['split']
    demand(type(y)==int and y in items,'invalid split factor')
    items.remove(y)
    count[2]+=1
    excludes(Q,items,proof['out'],primes,count)
    excludes(Q//y,items,proof['in'],primes,count)

def verify(row):
    n,w,F,cert=(row[k] for k in ('n','width','factors','dual'))
    demand(type(n)==int and 3<=n<=1500 and type(w)==int and 1<=w<=n-2,'parameters')
    N=math.factorial(n)
    demand(len(F)>=2 and all(type(y)==int and y>0 for y in F),'factor domain')
    demand(sorted(set(F))==F and F[-1]-F[0]==w and math.prod(F)==N,'witness')
    W=w-1
    X,groups,dropped=starts(N,W)
    P={p for p in range(2,n+1) if all(p%d for d in range(2,math.isqrt(p)+1))}
    @functools.lru_cache(None)
    def admissible(y):return N%y==0
    count=[0,0,0]
    used=set()
    for x in sorted(X):
        if not admissible(x):continue
        L=[y for y in range(x+1,x+W+1) if admissible(y)]
        Q,rem=divmod(x*math.prod(L),N)
        if rem:continue
        if str(x) in cert:
            used.add(str(x))
            proof=cert[str(x)]
        else:proof='div'
        excludes(Q,L,proof,P,count)
    # A redundant proof supplied for a start independently eliminated by the
    # checker's sharper screen is checked directly for completeness.
    for label in set(cert)-used:
        x=int(label)
        demand(x>=2 and admissible(x),'bad additional label')
        L=[y for y in range(x+1,x+W+1) if admissible(y)]
        Q,rem=divmod(x*math.prod(L),N)
        demand(not rem,'spurious extra certificate')
        excludes(Q,L,cert[label],P,count)
    return n,w,len(F),groups,dropped,len(X),*count

if __name__=='__main__':
    print('n,width,factor_count,groups,groups_eliminated_2adic,surviving_starts,product_rejections,weight_rejections,branch_nodes')
    seen=set()
    for path in sys.argv[1:]:
        with open(path) as f:
            for line in f:
                row=json.loads(line)
                demand(row['n'] not in seen,'duplicate n')
                seen.add(row['n'])
                print(*verify(row),sep=',',flush=True)

