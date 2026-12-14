#!/usr/bin/env python3
"""Finite exact certificate for the universal two-index inequality, H=103.
Only Python's standard library is used; integer rounding is always outward.
"""
from fractions import Fraction as F
from math import gcd
H=103
S=10**10
def d(h,x):
    a,b=x.numerator,x.denominator
    if not a: return F(1,h*(h-1))
    r=(h*a)%b
    t=min(F(r,a),F(b-r,b-a))
    return t/(h*(h-t))
def ceilfrac(x):
    return -((-x.numerator)//x.denominator)
def main():
    grid=sorted({F(a,b) for b in range(1,H+1) for a in range(b//2+1) if gcd(a,b)==1})
    D=[[int(S*d(h,x)) for h in range(2,H+1)] for x in grid]
    x0,y0=F(1,3),F(1,2)
    D0=sum(min(d(h,x0),d(h,y0)) for h in range(2,H+1))
    ref=ceilfrac(S*D0)
    dx=[ceilfrac(S*abs(x-x0)/4) for x in grid]
    dy=[ceilfrac(S*abs(y-y0)/4) for y in grid]
    tested=0
    for j,v in enumerate(D):
        for i in range(j+1):
            if not dx[i] and not dy[j]: continue
            need=ref+max(dx[i],dy[j])
            acc=0
            for a,b in zip(D[i],v):
                acc+=a if a<b else b
                if acc>=need: break
            if acc<need: raise ArithmeticError((grid[i],grid[j],acc,need))
            tested+=1
    print(f"prefix H={H}, grid={len(grid)}, verified strict/non-strict comparisons={tested}, exact equality at (1/3,1/2)")
    print("D_H(1/3,1/2) =",D0)
    tail=122*(F(1,103**2)+F(1,6*103))
    if tail>=F(1,4):raise ArithmeticError(tail)
    print("tail Lipschitz loss at most",tail,"< 1/4")
    # A certified lower approximation to the limiting value via positive partial sums
    L=sum(S//(h*(h-1)) for h in range(7,60000,6))+sum(S//(h*(2*h-1)) for h in range(5,60000,6))
    if L<=7336*S//100000:raise ArithmeticError(L)
    print(f"limiting D(1/3,1/2) >= {L}/{S} > 0.07336")
if __name__=="__main__":
    main()

