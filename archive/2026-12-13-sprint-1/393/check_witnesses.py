#!/usr/bin/env python3
import sys, csv, math
if len(sys.argv)!=2: raise SystemExit("Usage: python3 check_witnesses.py TABLE.csv")
with open(sys.argv[1], encoding='ascii') as f:
    rows=list(csv.DictReader(f))
if not rows: raise ValueError("empty table")
best=0; at=[]
for n,r in enumerate(rows,3):
    v=list(map(int,r['factors'].split()))
    width=int(r['width'])
    if n!=int(r['n']) or len(v)!=int(r['factor_count']) or len(v)<2 or min(v)<1 or v!=sorted(set(v)) or max(v)-min(v)!=width or math.prod(v)!=math.factorial(n):
        raise ValueError(f"invalid row for n={n}")
    if n-width>best: best=n-width; at=[]
    if n-width==best: at.append(n)
print(f"Verified {len(rows)} literal products and widths from n=3 through {n}. Largest deficit: {best}, at {at}.")

