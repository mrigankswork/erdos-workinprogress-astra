"""Exact finite height scan of all 13 k=8 product-ratio classes.
Usage: python -B verify_677_eight_height.py [decimal exponent, default 1200].
Tests all smaller start indexes 0<=n<10**exponent, with no cap on m.
"""
import sys
from fractions import Fraction
from itertools import product
from math import isqrt, prod
assert __debug__
def mul(x):
    return (x*x-1)*(x*x-9)*(x*x-25)*(x*x-49)
def cdiv(a,b):
    assert b>0
    return -((-a)//b)
def scan(a,b,H):
    C=2*H+9
    S=1<<(2*C.bit_length()+6)
    # The floor of the eighth root, by three exact integer square roots.
    R=isqrt(isqrt(isqrt(b*S**8//a)))
    assert a*R**8<=b*S**8<a*(R+1)**8
    assert S<R<2*S
    for n in range(4):
        x=2*n+9
        for y in range(x+16,2*x,2):
            assert a*mul(y)!=b*mul(x)
    f,g=R,S
    p,pp,q,qq=1,0,0,1
    L=16
    exact=0
    checked=0
    modulus=65537
    while L<C:
        while (f//g)*q+qq<=L:
            w=f//g
            p,pp=w*p+pp,p
            q,qq=w*q+qq,q
            f,g=g,f%g
            assert g
        E=p*S-q*R
        assert abs(E)*L<=S and q<=L and E
        assert abs(p*qq-pp*q)==1
        if q==1: pinv=0
        else: pinv=qq if (p*qq-pp*q)==1 else -qq
        tol=27*q*S//L
        # |z|<29; using the constant term of the equation, z=0 implies
        # X=t*q,Y=t*p and t^2 divides 11025*(b-a).
        # Bounding t by sqrt is enough, and this branch can be checked once per convergent.
        zmax=2+27*q//L+1
        m0,m1=sorted((E*L,E*min(2*L-1,C-1)))
        for z in range(max(-zmax,cdiv(m0-tol,S)),min(zmax,(m1+tol)//S)+1):
            if z==0:
                hi=min(2*L-1,C-1,q*isqrt(11025*(b-a)))
                lo=L
            else:
                J=abs(E)
                Z=z*S if E>0 else -z*S
                lo=max(L,cdiv(Z-tol,J))
                hi=min(2*L-1,C-1,(Z+tol)//J)
            for x in range(lo+(pinv*z-lo)%q, hi+1, q):
                if x%2==0:continue
                y=(p*x-z)//q
                if y<x+16 or y%2==0:continue
                checked+=1
                if (a*mul(y%modulus)-b*mul(x%modulus)) % modulus:continue
                exact+=1
                assert a*mul(y)!=b*mul(x), (a,b,x,y)
        L*=2
    print(f'{b}/{a} sieved={checked} exact={exact} PASS',flush=True)
if __name__=='__main__':
    H=10**(int(sys.argv[1]) if len(sys.argv)>1 else 1200)
    R=sorted(r for e in product((-1,0,1),repeat=3)
        if (r:=prod(Fraction(p)**k for p,k in zip((3,5,7),e)))>1)
    assert len(R)==13
    for r in R:scan(r.denominator,r.numerator,H)
