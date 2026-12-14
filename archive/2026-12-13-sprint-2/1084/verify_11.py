"""Companion to verify_1084.py: rule out 30 unit contacts on 11 points.
Everything, including the matrix inertia calculation, is exact integer arithmetic.
"""
from verify_1084 import gen,graphs,valid,circ,hints
def canon(A):
    N=len(A)
    def rec(order,parts):
        while parts and len(parts[0])==1:
            x=parts[0][0]
            order=order+(x,)
            parts=[tuple(y for y in P if (A[x]>>y&1)==b) for P in parts[1:] for b in (1,0)];parts=[P for P in parts if P]
        if not parts:return tuple(sum((A[x]>>y&1)<<j for j,y in enumerate(order)) for x in order)
        return max(rec(order,[(x,),tuple(z for z in parts[0] if z!=x)]+parts[1:]) for x in parts[0])
    return rec((),[tuple(x for x in range(N) if A[x].bit_count()==d) for d in sorted(set(y.bit_count() for y in A),reverse=True)])


from itertools import combinations,product,combinations_with_replacement,permutations
from functools import lru_cache
from collections import Counter
def tab(R):
    # intervals in units of 1/R: zero = contact, j>=1 = [R+j-1,R+j]
    B=[(R,R)]+[(R+j-1,R+j) for j in range(1,2*R+1)]
    def feasible(i,j,k,l):
        a,A=B[i]
        if a+B[l][0]>4*R:return False
        L=[];U=[]
        for x,y,z in product(B[j],B[k],B[l]):
            H=4*x*y-(x+y-z)**2
            L.append((4*R-A)*H-4*x*y*z)
            U.append((4*R-a)*H-4*x*y*z)
        return min(L)<=0 and 4*max(U)+(4*R-a)*sum(int(v!=0) for v in (j,k,l))>=0
    T=[[] for _ in range(16)]
    for i in range(2*R+1):
        for j,k,l in combinations_with_replacement(range(2*R+1),3):
            if not feasible(i,j,k,l):continue
            for x,y,z in sorted(set(permutations((j,k,l)))):
                quad=(i,x,y,z)
                T[sum(1<<u for u,q in enumerate(quad) if q==0)].append(quad)
    ret={}
    for q,tt in enumerate(T):
        V=[[0 for i in B] for j in range(4)]
        for h,t in enumerate(tt):
            for j,v in enumerate(t): V[j][v]|=1<<h
        ret[q]=(V,(1<<len(tt))-1)
    return ret
def bits(m):
    while m:
        b=m&-m; m-=b; yield b.bit_length()-1
def instance(A,R,T):
    D=[1]; C=[];lookup={}
    for i,j in combinations(range(len(A)),2):
        if A[i]>>j&1:lookup[i,j]=0;continue
        m=(A[i]&A[j]).bit_count()
        mmax=R if m>=4 else (5*R+2)//3 if m==3 else 2*R
        lookup[i,j]=len(D);D.append((1<<(mmax+1))-2)
    for i,j in combinations(range(len(A)),2):
        for u,v,w in combinations(bits(A[i]&A[j]),3):
            X=(lookup[i,j],lookup[u,v],lookup[u,w],lookup[v,w])
            C.append((X,*T[sum(1<<u for u,q in enumerate(X) if q==0)]))
    return D,C,lookup
def check(A,R,T,prt=False):
    D,C,lookup=instance(A,R,T)
    B=Counter(x for X,V,Z in C for x in X)
    nodes=0
    def rec(D):
        nonlocal nodes
        nodes+=1
        while True:
            changed=False
            for X,V,Z in C:
                for x,v in zip(X,V):
                    if x==0: continue
                    mask=0
                    for i in bits(D[x]):mask|=v[i]
                    Z&=mask
                    if not Z: return False
                if not Z: return False
                for x,v in zip(X,V):
                    if x==0:continue
                    d=sum(1<<i for i in bits(D[x]) if Z&v[i])
                    if d!=D[x]:
                        D[x]=d; changed=True
            if not changed:break
        if spectral(A,D,R,lookup,2):return False
        arg=[(D[x].bit_count(),-B[x],x) for x in B if D[x].bit_count()>1]
        if not arg:
            if prt:print({p:list(bits(D[x])) for p,x in lookup.items() if x})
            return True
        x=min(arg)[-1]
        for i in bits(D[x]):
            d=D.copy();d[x]=1<<i
            if rec(d):return True
        return False
    ans=rec(D)
    return ans,nodes


def inertia(G): # integer symmetric matrix
    from math import gcd
    a=b=0
    while G:
        n=len(G)
        idx=next((i for i in range(n) if G[i][i]!=0),None)
        if idx is None:
            # A 2x2 off-diagonal block: add row j to row i and column j to i.
            ij=next(((i,j) for i in range(n) for j in range(i) if G[i][j]),None)
            if ij is None:break
            idx,j=ij
            G[idx]=[x+y for x,y in zip(G[idx],G[j])]
            for row in G:row[idx]+=row[j]
        if idx!=0:
            G[0],G[idx]=G[idx],G[0]
            for row in G:row[0],row[idx]=row[idx],row[0]
        v=G[0][0];sn=1 if v>0 else -1
        if v>0:a+=1
        else:b+=1
        G=[[sn*(v*G[i][j]-G[i][0]*G[0][j]) for j in range(1,n)] for i in range(1,n)]
        C=gcd(*(x for row in G for x in row))
        if C>1:G=[[x//C for x in row] for row in G]
    return a,b
def spectral(A,D,R,lookup,mode=1):
    n=len(A)
    # For n=12, a nonedge without a common neighbor must have a checked
    # three-edge path before using [1,9] below. The n=11 run never needs it.
    for (i,j),x in lookup.items():
        if x and not (A[i]&A[j]) and not any(A[k]&A[j] for k in bits(A[i])):
            raise AssertionError(('diameter premise',i,j))
    W=[[0]*n for _ in A]
    M=[[0]*n for _ in A]
    for (i,j),x in lookup.items():
        if x==0:l=h=R
        elif (A[i]&A[j]).bit_count()<2:l,h=R,4*R if A[i]&A[j] else 9*R
        else:l,h=R+(D[x]&-D[x]).bit_length()-2,R+D[x].bit_length()-1
        M[i][j]=M[j][i]=l+h
        W[i][j]=W[j][i]=h-l
    def run(J):
        E=[sum(W[i][j] for j in J) for i in J]
        v=J[-1]
        for sign in (1,-1):
            G=[[M[i][j]-M[i][v]-M[v][j]+sign*(E[-1]+int(i==j)*E[k]) for j in J[:-1]] for k,i in enumerate(J[:-1])]
            pos,neg=inertia(G)
            if sign==1 and neg>3 or sign==-1 and pos>0:return True
        return False
    if run(list(range(n))):return True
    if mode>=2:
        J=list(range(n))
        while len(J)>5:
            J.remove(max(J,key=lambda i:sum(W[i][j] for j in J)))
            if run(J):return True
    return False

def lower():
    for n in [10,11,12]:
        P=[(3*i,3*j,0) for i,j in [(0,0),(1,0),(0,1),(1,1),(2,0),(0,2)][:n-6]]
        P.extend((3*i+1,3*j+1,h) for i,j in ((0,0),(1,0),(0,1)) for h in (-1,1))
        W=Counter((a-x)**2+(b-y)**2+(a-x)*(b-y)+6*(c-z)**2 for (a,b,c),(x,y,z) in combinations(P,2))
        if min(W)!=9 or W[9]!=4*n-15:raise AssertionError(W)
        print('lower',n,dict(sorted(W.items())))
def run():
    lower()
    totals=Counter()
    survivors=set()
    for D in gen(11,60,5):
        for A in graphs(D):
            totals['generated']+=1
            if not valid(A): continue
            totals['cycles_pass']+=1
            if not circ(A): continue
            totals['circle_pass']+=1
            h=hints(A)
            totals[h]+=1
            if h=='other':survivors.add(canon(A))
    print('counts',dict(totals),len(survivors),flush=True)
    T=tab(8);nodes=[]
    for A in sorted(survivors):
        possible,cnt=check(A,8,T)
        if possible: raise AssertionError(('not excluded',A))
        nodes.append(cnt)
    print('all excluded; branch-node histogram',dict(sorted(Counter(nodes).items())))
    return survivors
if __name__=='__main__':run()

