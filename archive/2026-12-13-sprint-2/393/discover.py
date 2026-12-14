#!/usr/bin/env python3
"""Find and certify exact widths of distinct positive factorizations of n!.
Floating-point optimization is a discovery tool only. Use verify.py for proof.
Usage: python3 discover.py results.jsonl 100 512 699 798-800
"""
import os
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import json, math, sys, functools
from collections import Counter
import numpy as np
from scipy.optimize import linprog, milp, Bounds, LinearConstraint

def root(N,t):
    # Approximation used only as a starting point; check both exact endpoints.
    s=math.log2(N)/t
    j=max(0,int(s)-45)
    x=int(2.0**(s-j))<<j
    if x**t<=N<(x+1)**t: return x
    if x**t<N:
        x=((t-1)*x+N//(x**(t-1)))//t+1
    while True:
        y=((t-1)*x+N//(x**(t-1)))//t
        if y>=x:break
        x=y
    if not x**t<=N<(x+1)**t:raise ArithmeticError('bad root')
    return x

def intervals(N,W):
    out=[]
    for t in range(W+1,1,-1):
        r=root(N,t)
        a=max(2,r-W)
        if a>r:continue
        if out and a<=out[-1][1]+1:
            out[-1][1]=max(out[-1][1],r)
        else:out.append([a,r])
    return out

def screens(n,N,W,stats):
    # A superset of all feasible starts, with a lower bound on required width.
    v2=n-n.bit_count()
    for u,v in intervals(N,W):
        step=max(1,(W+1)//2)
        for lo in range(u,v+1,step):
            hi=min(v,lo+step-1)
            stats['window_starts']+=hi-lo+1
            b=((hi+W)^(lo-1)).bit_length()-1
            remaining=W-W.bit_count()+b-v2
            for z in range(hi+(hi&1),lo+W+1,2):
                if remaining<0:break
                if N%z:remaining-=(z&-z).bit_length()-1
            if remaining<0:continue
            stats['after_v2']+=hi-lo+1
            S=[z if N%z==0 else 1 for z in range(lo,hi+W+1)]
            P=math.prod(S[:W+1])
            for j,x in enumerate(range(lo,hi+1)):
                if j:P=P//S[j-1]*S[j+W]
                if S[j]==1:continue
                Q,r=divmod(P,N)
                if r:continue
                s=W
                while s>0:
                    y=S[j+s]
                    if Q%y:break
                    Q//=y;s-=1
                stats['after_product']+=1
                yield x,s,[z for z in S[j:j+W+1] if z>1]

def primes(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,math.isqrt(p)+1))]

def decompose(m,P):
    d={}
    for p in P:
        if m==1:break
        if m%p==0:
            e=0
            while not m%p:m//=p;e+=1
            d[p]=e
    if m!=1:raise ValueError('non-smooth factor')
    return d

def subset(Q,items,P,stats,cache):
    # Return (witness set, None) or (None, certificate).
    items=[y for y in items if Q%y==0]
    if Q==1:return [],None
    if math.prod(items)%Q:return None,'div'
    demand=decompose(Q,P)
    K=list(demand)
    for y in items:
        if y not in cache:cache[y]=decompose(y,P)
    A=np.array([[cache[y].get(p,0) for y in items] for p in K],dtype=np.int64)
    b=np.array([demand[p] for p in K],dtype=np.int64)
    stats['lp_nodes']+=1
    m=len(items)
    dual=linprog(np.r_[-b,np.ones(m)],A_ub=np.c_[A.T,-np.eye(m)],b_ub=np.zeros(m),
                 bounds=[(-1,1)]*len(K)+[(0,None)]*m,method='highs')
    if dual.x is not None:
        for scale in (1,6,60,10**7):
            c=np.rint(dual.x[:len(K)]*scale).astype(np.int64)
            if c@b>np.maximum(c@A,0).sum():
                return None,{'weights':[[p,int(v)] for p,v in zip(K,c) if v]}
    lp=linprog(np.ones(m),A_eq=A,b_eq=b,bounds=(0,1),method='highs')
    def read(sol):
        if sol.x is not None:
            omit=[y for y,z in zip(items,sol.x) if z>.5]
            if math.prod(omit)==Q:return omit
        return None
    found=read(lp)
    if found is not None:return found,None
    stats['mip_nodes']+=1
    ip=milp(np.ones(m),integrality=1,bounds=Bounds(0,1),constraints=LinearConstraint(A,b,b),
            options={'time_limit':.5})
    found=read(ip)
    if found is not None:return found,None
    # No inference from failure of either oracle. Split and prove both cases.
    j=0 if lp.x is None else int(np.argmin(abs(lp.x-.5)))
    y=items[j]
    left=items[:j]+items[j+1:]
    stats['branches']+=1
    a,pa=subset(Q,left,P,stats,cache)
    if a is not None:return a,None
    bsol,pb=subset(Q//y,left,P,stats,cache)
    if bsol is not None:return [y]+bsol,None
    return None,{'split':y,'out':pa,'in':pb}

def solve(n):
    if not 3<=n<=1500:raise ValueError(n)
    N=math.factorial(n);P=primes(n);stats=Counter();cache={}
    W=n-3
    starts=list(screens(n,N,W,stats)) if W>0 else []
    starts.sort(key=lambda v:(v[1],v[0]))
    prior={}
    for w in range(max(1,starts[0][1]) if starts else W+1,W+1):
        cert={}
        for x,d,L in starts:
            if d>w:break
            present=[y for y in L if y<=x+w]
            Q,rem=divmod(math.prod(present),N)
            if rem:continue
            out,proof=subset(Q,present[1:],P,stats,cache)
            if out is not None:
                witness=sorted(set(present)-set(out))
                if math.prod(witness)!=N or witness[-1]-witness[0]!=w:
                    raise ArithmeticError('invalid witness')
                return dict(n=n,width=w,factors=witness,dual=prior,statistics=dict(stats))
            if proof!='div':cert[str(x)]=proof
        prior=cert
    return dict(n=n,width=n-2,factors=list(range(2,n+1)),dual=prior,statistics=dict(stats))

if __name__=='__main__':
    with open(sys.argv[1],'w') as out:
        for arg in sys.argv[2:]:
            bounds=[int(x) for x in arg.split('-')]
            for n in range(bounds[0],bounds[-1]+1):
                obj=solve(n)
                print(json.dumps(obj,separators=(',',':')),file=out,flush=True)
                print(n,obj['width'],len(obj['factors']),len(obj['dual']),obj['statistics'],flush=True)

