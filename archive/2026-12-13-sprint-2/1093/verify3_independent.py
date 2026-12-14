"""Independent certificate of the 3-entry inequality for H=1999.
No C++, Farey enumeration, grid search routine, floating point or nonstandard modules.
Dyadic splits of 8 initial boxes, with a scale divisible by the reference denominators.
All pruning is by concavity on *whole boxes*.  Run with python3 verify3_independent.py
or python3 verify3_independent.py <H>, preserving the parameter in the statement.
"""
from math import ceil, gcd
from fractions import Fraction as Q
from itertools import product
from sys import argv
H=int(argv[1]) if len(argv)>1 else 1999
S=10**14
L=30*2**32
center=(L//3,2*L//5,L//2)
corners=tuple(product(range(2),repeat=3))
# A fixed, known template: W_h=min of the three tent heights at center.
R=(Q(1,3),Q(2,5),Q(1,2))
def tent(r,h):
    u=(h*r)%1
    return min(u/r,(1-u)/(1-r))
W=[min(tent(x,h) for x in R) for h in range(30)]
def ref(h):
    t=W[h%30]
    return t/(h*(h-t))
base=sum(ref(h) for h in range(2,H+1))
goal=ceil(S*base)
# Exact piecewise linear d_h: if t/h is a local minimum, cost=0.
# Between successive minima a/h,(a+1)/h use the smaller of the two
# slopes 1/a and -1/(h-a-1) applied to the distances to the minima.
# A missing segment at the left boundary is represented by S, safely
# above S*d_h; the right boundary cannot occur on [0,1/2] except at
# h=2,z=1/2 where cost is exactly 0.
def low(t,h):
    a,r=divmod(h*t,L)
    if a and not r:return 0
    pos=(S*r)//(a*h*L) if a else S
    neg=(S*(L-r))//((h-a-1)*h*L)
    return min(pos,neg)
def prove(box):
    req=[]
    has_center=False
    for p in corners:
        d=max(abs(edge[i]-r) for edge,i,r in zip(box,p,center))
        if d==0:has_center=True
        else:req.append((p,goal+(S*d+40*L-1)//(40*L)))
    for h in range(2,H+1):
        # One skipped band invalidates equality at the central corner
        # unless that individual band already vanishes there.
        if any((lo*h)//L < (hi*h-1)//L for lo,hi in box):
            if has_center and W[h%30]:return False
            continue
        a,b,c=[(low(lo,h),low(hi,h)) for lo,hi in box]
        next_req=[]
        for p,remaining in req:
            i,j,k=p
            remaining-=min(a[i],b[j],c[k])
            if remaining>0:next_req.append((p,remaining))
        req=next_req
        # The center needs every possibly nonzero band checked.
        if not req and not has_center:return True
    return not req
def main():
    nodes=discard=passed=levelmax=0
    blocks=[((0,a),(a,L//2)) for a in center[:2]]+[((0,L//2),)]
    stack=[(box,0) for box in product(*blocks)]
    while stack:
        box,level=stack.pop()
        nodes+=1
        levelmax=max(levelmax,level)
        if any(box[i][0]>box[j][1] for i in range(3) for j in range(i+1,3)):
            discard+=1
            continue
        if prove(box):
            passed+=1
            continue
        i=max(range(3),key=lambda j:box[j][1]-box[j][0])
        l,r=box[i]
        m=(l+r)//2
        if m==l:raise ArithmeticError((box,level))
        for edge in [(l,m),(m,r)]:stack.append((box[:i]+(edge,)+box[i+1:],level+1))
    if discard+passed!=(nodes+4)//2:raise ArithmeticError('lost subbox')
    print('PASS H=%d scale=%d upward baseline=%d' %(H,S,goal))
    print('boxes',nodes,'ordering-discarded',discard,'concavity-certified',passed,'max-depth',levelmax)
    print('global prefix slope >= 1/40')
    if H%30==19:
        idx=[j for j in range(30) if gcd(H+1+j,30)==1]
        t=sum(30-j for j in idx)
        s=3*sum(1+abs(j-Q(29,2)) for j in range(30))
        if t!=100 or s!=765:raise ArithmeticError((s,t))
        loss=(s+6*t*(1+Q(2,H)))*(Q(1,H*H)+Q(1,30*H))
        if loss>=Q(1,40):raise ArithmeticError('tail too large')
        print('tail constant <=',loss,'remaining gain >=',Q(1,40)-loss)
if __name__=='__main__':main()
