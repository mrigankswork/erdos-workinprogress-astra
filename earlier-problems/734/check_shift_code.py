#!/usr/bin/env python3
"""Validate a vertical-translation quotient for #734, optionally expand it.

Input {"p": prime, "templates": [[[x,y],...],...]}; each template assigns
one y in F_p to each x in its support. The point set is F_p × F_p.
"""
import argparse
from collections import Counter
from itertools import combinations
import json
from math import isqrt


def check(p, templates):
    if not isinstance(p,int) or p < 2 or any(p%d == 0 for d in range(2,isqrt(p)+1)):
        raise ValueError("p must be prime")
    full = (1 << p) - 1
    diffs = {}
    sizes = Counter()
    for raw in templates:
        f = sorted(tuple(z) for z in raw)
        if not 2 <= len(f) <= p:
            raise ValueError("template support must have size 2..p")
        if any(not (isinstance(x,int) and isinstance(y,int) and 0<=x<p and 0<=y<p) for x,y in f):
            raise ValueError("invalid coordinate")
        if len({x for x,y in f}) != len(f):
            raise ValueError("multiple values at one x")
        sizes[len(f)] += 1
        for (x,u),(y,v) in combinations(f,2):
            bit = 1 << ((v-u)%p)
            old = diffs.get((x,y),0)
            if old & bit:
                raise ValueError(f"duplicate difference on fibers {x},{y}")
            diffs[x,y] = old | bit
    if len(diffs) != p*(p-1)//2 or any(v != full for v in diffs.values()):
        raise ValueError("missing cross-fiber difference")
    hist = {k:p*c for k,c in sizes.items()}
    hist[p] = hist.get(p,0) + p  # one full vertical block per fiber
    maximum = max(hist.values())
    return {"n":p*p,"templates_per_size":dict(sorted(sizes.items())),
            "block_size_histogram":dict(sorted(hist.items())),"max_frequency":maximum,
            "ratio":maximum/p}


def expand(p,templates):
    return {"n": p*p, "blocks":
            [[x*p+((y+c)%p) for x,y in f] for f in templates for c in range(p)] +
            [[x*p+y for y in range(p)] for x in range(p)]}


if __name__ == '__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('file'); a.add_argument('--expand')
    args=a.parse_args()
    with open(args.file) as f: doc=json.load(f)
    print(json.dumps(check(doc['p'],doc['templates']),indent=2))
    if args.expand:
        with open(args.expand,'w') as f: json.dump(expand(doc['p'],doc['templates']),f)
