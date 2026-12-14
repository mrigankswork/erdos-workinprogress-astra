#!/usr/bin/env python3
"""Integer support-only relaxation of the tight C=3 shift template problem."""
import argparse
from itertools import combinations
import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import milp, Bounds, LinearConstraint

p=argparse.ArgumentParser()
p.add_argument('prime',type=int)
p.add_argument('--seconds',type=float,default=45)
args=p.parse_args(); q=args.prime
pair_index={e:i for i,e in enumerate(combinations(range(q),2))}
supports=[s for k in range(2,q) for s in combinations(range(q),k)]
rr=[]; cc=[]
for i,s in enumerate(supports):
    rows=[pair_index[e] for e in combinations(s,2)]+[len(pair_index)+len(s)-2]
    rr+=rows; cc += [i]*len(rows)
target=np.array([q-2]*len(pair_index)+[3]*(q-2))
mat=coo_matrix((np.ones(len(rr)),(rr,cc)),shape=(len(target),len(supports))).tocsc()
s=milp(np.zeros(len(supports)),integrality=np.ones(len(supports)),bounds=Bounds(0,3),
       constraints=LinearConstraint(mat,target,target),options={'time_limit':args.seconds})
print(f'p={q} status={s.status} {s.message}',flush=True)
if s.x is not None:
    m=np.rint(s.x).astype(int)
    assert np.array_equal(mat@m,target)
    print(json.dumps([support for support,c in zip(supports,m) for _ in range(c)]))
