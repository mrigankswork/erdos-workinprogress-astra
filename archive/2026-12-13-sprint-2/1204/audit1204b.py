#!/usr/bin/env python3
"""Checks witnesses, greedy values and optional overlaps; not minimality."""
import csv
from math import isqrt
import sys

def check(ok,why):
    if not ok:
        raise ValueError(why)

def table(path):
    with open(path,encoding='ascii',newline='') as f:
        return list(csv.DictReader(f))

rows = table(sys.argv[1])
K = len(rows)
check(K>=93, "expected a contiguous table through at least 93")
primes = [p for p in range(2,K+1)
          if all(p%d for d in range(2,isqrt(p)+1))]

def admissible(v):
    return all(len({a%p for a in v})<p for p in primes if p<=len(v))

g = []
x = 0
while len(g)<K:
    if admissible(g+[x]):
        g.append(x)
    x+=1
fail=[]
for k,row in enumerate(rows,1):
    a = list(map(int,row["witness"].split()))
    S = int(row["min_sum"])
    G = int(row["greedy_sum"])
    check(int(row["k"])==k and len(a)==k and a==sorted(set(a)) and min(a)==0, k)
    check(admissible(a) and sum(a)==S and sum(g[:k])==G and S<=G,k)
    if S<G:
        fail.append(k)
check(fail==list(range(93,K+1)), "unexpected pattern of greedy failure")
print("Checked witnesses and greedy sums at every k through",K)
v = sorted((set(g[:93])-{282,530}) | {366,440})
check(len(v)==93 and admissible(v) and sum(v)==22474 and sum(g[:93])==22480,"exchange")
for p in primes:
    if p>93: break
    old=set(range(p))-{a%p for a in g[:93]}
    new=set(range(p))-{a%p for a in v}
    if p==37:
        check(old=={33} and new=={23},"modulo 37")
    else:
        check(bool(old&new),p)
print("First greedy failure certified by table and explicit residue-37 exchange.")
for path in sys.argv[2:]:
    tested=0
    for row in table(path):
        i=int(row["k"])
        if i<=K:
            check((row["min_sum"],row["greedy_sum"])==
                  (rows[i-1]["min_sum"],rows[i-1]["greedy_sum"]),i)
            tested+=1
    print("Compared",tested,"overlapping scores with",path)

