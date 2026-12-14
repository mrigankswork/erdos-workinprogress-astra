"""Exhaustive, integer-only contact-graph certificate in R^3.  Python 3.10+.
See Proof_1084.md for geometry, coverage and the three residual graphs.
A[i] is the neighbor bitmask of vertex i; all indices are zero-based.
"""
from itertools import combinations, product, permutations
from collections import Counter,defaultdict
def members(mask):
    while mask:
        b=mask&-mask; mask-=b
        yield b.bit_length()-1
def graphs(D):
    n=len(D)
    A=[0]*n
    def rec(i):
        if i==n: yield tuple(A);return
        rem=D[i]-A[i].bit_count()
        if not 0<=rem<=n-1-i:return
        groups=defaultdict(list)
        for j in range(i+1,n):
            groups[D[j],A[j]].append(j)
        choices=[]
        for (d,r),g in groups.items():
            t=d-r.bit_count()
            if not 0<=t<=n-1-i:return 
            choices.append([g[:j] for j in range(len(g)+1) if not (t==0 and j>0 or t==n-1-i and j<len(g))])
        for z in product(*choices):
            if sum(map(len,z))!=rem:continue
            adj=sum(z,[])
            for j in adj:
                A[i]|=1<<j; A[j]|=1<<i
            ok=True
            for j in range(i):
                mask=A[i]&A[j]
                if mask.bit_count()>5 or any((mask&A[h]).bit_count()>=3 for h in range(j)):
                    ok=False; break
            if ok:yield from rec(i+1)
            for j in adj:
                A[i]^=1<<j; A[j]^=1<<i
    yield from rec(0)

def valid(A):
    for u,v in combinations(range(len(A)),2):
        C=A[u]&A[v]
        if C.bit_count()<3:continue
        edges=sum((A[x]&C).bit_count() for x in members(C))//2
        if A[u]>>v&1 and edges>=C.bit_count(): return False
        for X in combinations(members(C),3):
            if all(A[x]>>y&1 for x,y in combinations(X,2)) and ((A[u]>>v&1) or C.bit_count()>3):return False
        if C.bit_count()==5 and any(all((A[x]&sum(1<<q for q in X)).bit_count()==2 for x in X) for X in combinations(members(C),4)):return False
    return True


def cliques(A,r):
    return [X for X in combinations(range(len(A)),r) if all(A[x]>>y&1 for x,y in combinations(X,2))]


def hints(A):
    G=range(len(A))
    T=cliques(A,4)
    for K in T:
        OUT=((1<<len(A))-1)^sum(1<<x for x in K)
        for a,b,c,d in permutations(K):
            if a>b or c>d: continue
            for e in members(A[a]&A[b]&OUT):
                for f in members(A[c]&A[d]&OUT):
                    if e==f or A[e]>>f&1:return 'H1'
                    if A[e]&A[f]&OUT:return 'H2'
        for a,b,c,d in permutations(K):
            if b>d:continue
            for e in members(A[b]&A[c]&OUT):
                for f in members(A[c]&A[d]&OUT):
                    if e!=f and A[e]&A[f]&OUT&A[a]:return 'H3'

    return 'other'
def circ(A,verbose=False):
 for u,v in combinations(range(len(A)),2):
    C=A[u]&A[v]
    if C.bit_count()<4: continue
    OUT=((1<<len(A))-1) ^ (C|1<<u|1<<v)
    B=[(a,b) for a,b in combinations(members(C),2) if (A[a]>>b&1 or A[a]&A[b]&OUT)]
    def ok(Y):return all((Y.index(a)-Y.index(b))%len(Y) in [1,len(Y)-1] for a,b in B)
    if not any(ok(Y) for Y in permutations(members(C))):
        if verbose:print('circ',u,v,B)
        return False
 return True

def gen(n,total,mindeg,maxdeg=None):
    if not n:
        if not total:yield ()
        return
    if maxdeg==None:maxdeg=n-1
    for d in range(min(maxdeg,total-(n-1)*mindeg),(total+n-1)//n-1,-1):
        for rest in gen(n-1,total-d,mindeg,d):
            yield (d,)+rest

def check_h3():
    # g in dyadic cubes with center (x,y,z)/d and radius 1/d
    def sq(v):return v*v
    def prodmax(b,h,c,k):return max((b+i*h)*(c+j*k) for i,j in product((-1,1),repeat=2))
    def rec(x,y,z,d):
        if sum(max(0,abs(t)-1)**2 for t in [x,y,z])>2*d*d:return 0
        if sum((abs(t)+1)**2 for t in [x,y,z])<2*d*d:return 0
        if max(x+y,y+z,x+z)>d+2:return 0
        for X,Z in [(x,z),(z,x)]:
            # (b-c)=(0,1,-1); n=(Y+Z-d, d-X, d-X).
            # c.n=Y+Z-X ; (c-d).n=Y+Z+X-2d
            if 2*(abs(y+Z-X)+3)**2<max(0,abs(y+Z-d)-2)**2+2*max(0,abs(d-X)-1)**2:return 0
            if prodmax(y+Z-X,3,y+Z+X-2*d,3)<0:return 0
        if d>=2**16:raise ValueError((x,y,z,d))
        return 1+max(rec(2*x+i,2*y+j,2*z+k,2*d) for i,j,k in product((-1,1),repeat=3))
    return max(rec(x,y,z,1) for x,y,z in product((-1,1),repeat=3))

def isomorphic(A,B):
    n=len(A)
    def rec(image,unused):
        x=len(image)
        if x==n:return True
        for y in members(unused):
            if A[x].bit_count()!=B[y].bit_count():continue
            if all((A[x]>>i&1)==(B[y]>>j&1) for i,j in enumerate(image)):
                if rec(image+(y,),unused^(1<<y)):return True
        return False
    return rec((),(1<<n)-1)

exceptional={
    9:[(254,381,403,419,71,75,51,269,142),
       (286,301,115,179,205,206,436,376,195)],
   10:[(252,828,331,647,675,339,421,601,614,410)]
}
def classify(n,m,prev):
    totals=Counter()
    for D in gen(n,2*m,m-prev):
        for A in graphs(D):
            totals['generated']+=1
            if not valid(A):continue
            totals['cycles_pass']+=1
            if not circ(A):continue
            totals['circle_pass']+=1
            h=hints(A)
            if h!='other':
                totals[h]+=1; continue
            for j,B in enumerate(exceptional.get(n,[])):
                if isomorphic(A,B):
                    totals['R'+str(n)+chr(97+j)]+=1
                    break
            else:raise AssertionError(('unexcluded',A))
    print(n,m,dict(totals))
def lower_bound():
    # units (x/2, y/sqrt(2), z/2)
    P=[(0,0,-1),(0,0,1)]
    for s in (-1,1):
        P.extend([(s,-1,0),(s,1,0),(2*s,0,-1),(2*s,0,1)])
    W=[(x-u)**2+2*(y-v)**2+(z-w)**2 for (x,y,z),(u,v,w) in combinations(P,2)]
    if min(W)!=4 or W.count(4)!=25:raise AssertionError(W)
    print('Ten points: histogram of four times squared distance',dict(sorted(Counter(W).items())))
if __name__=='__main__':
    print('H3 dyadic depth',check_h3())
    for n in range(6,10): classify(n,3*n-5,3*n-9)
    classify(10,26,21)
    lower_bound()

