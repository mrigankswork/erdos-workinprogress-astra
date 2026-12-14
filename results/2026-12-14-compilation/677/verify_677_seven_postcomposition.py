"""Exact finite algebra for the degree-five map in Erdos_677_Seven_Postcomposition.md.
Run with Python 3 and SymPy (tested with 1.14). Not a search for collisions.
"""
from fractions import Fraction
import sympy as S

t, z, r = S.symbols("t z r")
ratios = sorted({Fraction(2)**i * Fraction(3)**j * Fraction(5)**k
                 for i in range(-2, 3) for j in range(-1, 2) for k in range(-1, 2)})
ratios = [v for v in ratios if v > 1]
assert len(ratios) == 22
B = ((t**7-r**2)*z**5 - 42*(t**5-r**2)*z**3 - 44*(t**4-r**2)*z**2
     + 465*(t**3-r**2)*z + 900*(t**2-r**2))
disc = S.discriminant(B, z)
den = -1555200*r**4*t**4*(r**2-t**7)*(t-1)**4*(3*t+5)**2*(5*t+3)**2
quotient = S.cancel(disc / den)
assert S.Poly(quotient, t, r, domain=S.ZZ).degree(t) == 13
assert S.expand(disc - den*quotient) == 0


from itertools import permutations

def squarefree_hankel(P,Q,i,d,p=1009):
    u = S.Poly(P.as_expr(),t,modulus=p)
    v = S.Poly(Q.as_expr(),t,modulus=p)
    H = u*v
    assert H.degree()==20 and H.gcd(H.diff()).degree()==0
    seq = [S.Poly(13-7*i,t,modulus=p), v.diff()*u-i*u.diff()*v]
    for j in range(1,2*d):
        seq.append((j*H.diff()*seq[j]-H*seq[j].diff())*pow(j,-1,p))
    det = 0
    for perm in permutations(range(d+1)):
        inv = sum(a>b for j,a in enumerate(perm) for b in perm[j+1:])
        det += (-1)**inv * S.prod(seq[j+w] for j,w in enumerate(perm))
    M = det.exquo(H**(d*(d-1)))
    nominal_degree = 2*d*(19-d)
    assert nominal_degree-1<=M.degree()<=nominal_degree
    assert M.gcd(M.diff()).degree()==0

for v in ratios:
    q = S.Poly(quotient.subs(r,v),t).clear_denoms()[1].primitive()[1]
    p = S.Poly(v.denominator**2*t**7-v.numerator**2,t)
    assert q.degree()==13 and q.is_irreducible and p.is_irreducible
    assert (p*q).gcd((p*q).diff()).degree()==0
    # Every prime >29 is a unit in both leading coefficients.
    d = abs(int(q.discriminant()))
    h = abs(int(q.LC())*int(p.LC()))
    assert d and h
    for ell in S.primerange(2,30):
        while d%ell == 0: d //= ell
        while h%ell == 0: h //= ell
    assert d>1 and h==1

    for i in (-1,1,2,3):
        for e in range(1,4):
            squarefree_hankel(p,q,i,e)
    print(f"{str(v):>5}: degree 13, large prime, 12 squarefree binary Hankel forms", flush=True)
print("All 22 ratios passed.")
