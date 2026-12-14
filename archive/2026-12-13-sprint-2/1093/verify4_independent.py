"""Four-entry certificate independent of C++ Farey subdivision; Python stdlib only.
For proof see Pascal_four_tail.md. All bounds use exact integer arithmetic.
"""
from math import ceil, lcm, prod
from fractions import Fraction as Q
from itertools import product
from sys import argv
H=int(argv[1]) if len(argv)>1 else 6379
N=int(argv[2]) if len(argv)>2 else 100 # reciprocal of finite prefix gain
S=10**15
R=(Q(1,7),Q(1,3),Q(2,5),Q(1,2))
q=[r.denominator for r in R]
P=lcm(*q)
if P!=prod(q):raise ArithmeticError()
L=P*2**32
center=tuple(int(L*r) for r in R)
corner_ids=tuple(product(range(2),repeat=len(R)))
def tent(r,h):
    u=h*r%1
    return min(u/r,(1-u)/(1-r))
W=[min(tent(x,h) for x in R) for h in range(P)]
def ref(h):
    t=W[h%P]
    return t/(h*(h-t))
base=sum(ref(h) for h in range(2,H+1))
goal=ceil(S*base)
upper=Q(12382,10**6)
if base+sum(W)*(Q(1,H**2)+Q(1,P*H))>=upper:raise ArithmeticError('absolute target too low')
def low(t,h):
    a,r=divmod(h*t,L)
    if a and not r:return 0
    pos=(S*r)//(a*h*L) if a else S
    neg=(S*(L-r))//((h-a-1)*h*L)
    return min(pos,neg)
def prove(box):
    far=max(max(lo-r,r-hi) for (lo,hi),r in zip(box,center))*50>=L
    scale=1000 if far else N
    target=ceil(S*upper) if far else goal
    req=[]
    has_center=False
    for p in corner_ids:
        d=max(abs(edge[i]-r) for edge,i,r in zip(box,p,center))
        if d==0:has_center=True
        else:req.append((p,target+(S*d+scale*L-1)//(scale*L)))
    cap=min(H,L//max(r-l for l,r in box))
    if has_center and cap<H:return False
    for h in range(2,cap+1):
        if any((lo*h)//L < (hi*h-1)//L for lo,hi in box):
            if has_center and W[h%P]:return False
            continue
        a,b,c,d=[(low(lo,h),low(hi,h)) for lo,hi in box]
        following=[]
        for p,remaining in req:
            i,j,k,t=p
            remaining-=min(a[i],b[j],c[k],d[t])
            if remaining>0:following.append((p,remaining))
        req=following
        if not req and not has_center:return True
        if h%64==0 and any(v*h>S for p,v in req):return False
    return not req
def primitive():
    nu=sum(W)/P
    A=[0]
    for w in W:A.append(A[-1]+w-nu)
    if A.pop()!=0:raise ArithmeticError()
    cs=[next(n for n in range(P) if (n*r)%1==Q(1,k) and n%(P//k)==0) for k,r in zip(q,R)]
    Ds=[max(abs(A[(m+d)%P]-A[m]) for m in range(P)) for d in cs]
    C=sum(a*b for a,b in zip(q,Ds))
    nz=sum(bool(w) for w in W)
    B=max(1/r for r in R)
    maxima=[i for i,a in enumerate(A) if a==max(A)]
    print('period',P,'mean W',nu,'nonzero residues',nz,'peak bound',B)
    print('CRT shifts',*cs,'; finite differences',*(str(d) for d in Ds),'; C',C)
    print('maximal primitive at',*maxima)
    coef=3 if (H+1)%P in maxima else 4
    return (coef*C+B+2*B*nz*(1+Q(2,H))*(Q(1,H)+Q(1,P)))/H
def main():
    loss=primitive()
    print('tail loss <=',loss,'; target margin >=',Q(1,N)-loss)
    print('H=%d scale=%d upward baseline=%d'%(H,S,goal),flush=True)
    nodes=discard=passed=levelmax=0
    blocks=[((0,a),(a,L//2)) for a in center[:-1]]+[((0,L//2),)]
    stack=[(box,0) for box in product(*blocks)]
    n_start=len(stack)
    while stack:
        box,level=stack.pop()
        nodes+=1
        levelmax=max(levelmax,level)
        if any(box[i][0]>box[j][1] for i in range(4) for j in range(i+1,4)):
            discard+=1
            continue
        if prove(box):
            passed+=1
            continue
        i=max(range(4),key=lambda j:box[j][1]-box[j][0])
        l,r=box[i]
        m=(l+r)//2
        if m==l:raise ArithmeticError((box,level,[[float(Q(v,L)) for v in e] for e in box]))
        for edge in [(l,m),(m,r)]:stack.append((box[:i]+(edge,)+box[i+1:],level+1))
    if 2*(discard+passed)!=nodes+n_start:raise ArithmeticError('lost subbox')
    print('PASS: boxes',nodes,'ordering-discarded',discard,'concavity-certified',passed,'max-depth',levelmax)
    print('local prefix slope >=',Q(1,N),'or certified global gain >= e/1000 from absolute bound')
    if loss>=Q(1,N):raise ArithmeticError('tail too large')
if __name__=='__main__':main()
