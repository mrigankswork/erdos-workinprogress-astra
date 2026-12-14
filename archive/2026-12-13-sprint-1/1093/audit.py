#!/usr/bin/env python3
"""Audit log coverage, per-index divisor counts, and hits by independent integer arithmetic.
Negative-result replication additionally requires running search.cpp; this script
does NOT certify completeness from the output text alone.
"""
from math import comb, prod, isqrt
from pathlib import Path

def primes(k):
    return [p for p in range(2,k+1) if all(p%r for r in range(2, isqrt(p)+1))]
def choices(k,i,p):
    q=p
    # Independently count allowed exponents using residues of truncations.
    count=1
    while i%q >= k%q:
        count+=1
        q*=p
    return count
def audit(f,l,h):
    rows=Path(f).read_text().splitlines()
    expected=[(k,i) for k in range(l,h+1) for i in range(k)]
    if len(rows)!=len(expected):raise ValueError(f+" row count")
    test=[]
    totals=[0]*3
    for line,(k,i) in zip(rows,expected):
        a,b,N,s,r,*ns=map(int,line.split())
        P=primes(k)
        if (a,b)!=(k,i) or len(ns)!=r or not r<=s<=N:raise ValueError(line)
        if N!=prod(choices(k,i,p) for p in P):raise ValueError(line)
        if s<1:raise ValueError("the candidate m=k-i passes every preliminary test")
        for n in ns:
            C=comb(n,k)
            if n<2*k or any(C%p==0 for p in P):raise ValueError(line)
            sm=[]
            for j in range(k):
                t=n-j
                for p in P:
                    while t%p==0:t//=p
                if t==1:sm.append(j)
            if i not in sm:raise ValueError(line)
            test.append((k,i,n,len(sm)))
        totals=[a+b for a,b in zip(totals,(N,s,r))]
    print(f, len(rows), "rows; candidates, filter survivors, hits:",*totals)
    return totals,test
if __name__=="__main__":
    _,hits=audit("test190.txt",190,190)
    if hits!=[(190,j,6617519208464295037527782616318420102084000+j,1) for j in (94,95)]:
        raise ValueError("k=190 regression failed")
    total=[0]*3
    for l,h in [(201,206),(207,212),(213,220),(221,225)]:
        counts,hits=audit(f"{l}_{h}.txt",l,h)
        total=[a+b for a,b in zip(total,counts)]
        if hits:raise ValueError(hits)
    print("All ranges after k=200:",*total)

