"""Independent exact verification of Pascal1093.tex inequality (2), no tent or rounding.
Usage: python3 verify_prefix_exact.py [H].  Standard library only, Python >=3.9.
"""
from fractions import Fraction as Q
from math import lcm
import sys

def verify(H):
    L=lcm(*range(1,H+1))
    S=L**2
    grid=sorted({Q(n,d) for d in range(1,H+1) for n in range(d//2+1)})
    G=[(g.numerator*(L//g.denominator)) for g in grid]
    grid_size=len(grid)
    print('H',H,'grid',grid_size,'scale',S)
    # All divisions below are exact.  The scaled h-cost given the coordinate t/L
    # is min_{1<=a<h} max(t*(L/a), (L-t)*(L/(h-a))) - L^2/h.
    # Use the direct variational definition, not the tent identity.
    d=[[] for _ in grid]
    for h in range(2,H+1):
        ab=[(L//a,L//(h-a)) for a in range(1,h)]
        for t,row in zip(G,d):
            row.append(min(max(t*A,(L-t)*B) for A,B in ab)-S//h)
            if not 0<=row[-1]<=S//(h*(h-1)):raise AssertionError()
    i0=G.index(L//3)
    j0=G.index(L//2)
    base=sum(min(u,v) for u,v in zip(d[i0],d[j0]))
    # Compute the exact *best* gain coefficient over all sorted grid pairs.
    # Discard a partial sum only if it already proves a ratio >= the best known.
    best=(1,1)
    loc=None
    cnt=0
    for i,x in enumerate(G):
        for j in range(i,grid_size):
            e=max(abs(x-L//3),L//2-G[j])
            if not e: continue
            cnt+=1
            threshold=base+(e*L*best[0]+best[1]-1)//best[1]
            acc=0
            for U,V in zip(d[i],d[j]):
                acc+=U if U<V else V
                if acc>=threshold: break
            else:
                best=acc-base,e*L
                loc=grid[i],grid[j]
    if cnt+1!=grid_size*(grid_size+1)//2 or Q(*best)<Q(1,4): raise AssertionError()
    print('noncentral pairs',cnt,'baseline',Q(base,S))
    print('minimum normalized gain',Q(*best),'at',*(str(t) for t in loc))
    if H==103:
        tail=122*(Q(1,H**2)+Q(1,6*H))
        if tail>=Q(1,4):raise AssertionError()
        print('tail upper',tail,'global gain at least',Q(*best)-tail)
if __name__=='__main__':verify(int(sys.argv[1]) if len(sys.argv)>1 else 103)
