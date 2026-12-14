"""Exact algebra checks for the three-determinant gap. Requires SymPy; no floating point."""
import sympy as s
from math import isqrt

k, i, x, U, V, b = s.symbols("k i x U V b")
A = [0] + [s.factor(s.summation((2*i-k-1)**(2*j), (i, 1, k))/(2*j*k))
           for j in range(1, 6)]
# Taylor coefficients of exp(sum_j -(2i-1) A[j] x^j), by logarithmic derivative.
g = [1]
for i in range(1,6):
    a = [1]
    for m in range(1,i+1):
        a.append(s.factor(-(2*i-1)*sum(j*A[j]*a[m-j] for j in range(1,m+1))/m))
    g.append(s.factor(-a[i]/(2*i-1)))
A = A[1]
G = sum(gi*x**i for i, gi in enumerate(g))
B2 = s.Poly(G**2-2*A*x, x)
B3 = s.Poly(G**3-3*A*x*G, x)
assert B2.nth(1)==B3.nth(1)==0
B, b23, b24, b25 = [s.factor(B2.nth(j)) for j in range(2,6)]
b32, b33, b34, b35 = [s.factor(B3.nth(j)) for j in range(2,6)]
c = s.factor(b32/B)
a = s.factor(b33-c*b23)
def eq(a, b):
    assert s.factor(a-b)==0, (a,b)
eq(A,(k**2-1)/6)
eq(B,2*(k**2-1)*(k**2-4)/45)
eq(c,9*(k**2-9)/(16*(k**2-4)))
eq(a,5*(k**2-9)*(k**2-1)**2/504)
eq(b32*A/(2*a),s.Rational(21,100))
W=U-V+1
N=U-2*V+4
M=U-3*V+9
K=U**2-3*U*V+V**2+7*U-3*V+1
h=U-4*V+16
al=s.factor(g[2]/A)
be=s.factor(b23/B)
d2=g[3]/A*W+g[2]
f2=b24/B*N
e0=W-s.Rational(21,100)*U
e1=((b34-c*b24-b32*g[2]/2)*N-c*b23*A*W/2-b32*A**2)/a
e2=((b35-c*b25)*K+(b32*b33-c*B*b23)-c*(A*b24*U*N/2+(A*A+g[2]*N/2)*b23*W+B*U*(g[3]*M+A*g[2])/2))/a
eq(e0-s.Rational(27,50)*U+3-h/4,0)
S=s.factor(e1+al*e0-s.Rational(27,25)*be*W+6*al-al*h)
eq(42000*S,(659*k**2-70331)*U-(2780*k**2-201980)*V+3200*k**2-454400)
T=s.factor(e2+al*U*e1+d2*e0-s.Rational(27,50)*(2*U*f2+be**2*W**2)+3*(2*d2+al**2*U)-h*(d2+s.Rational(3,2)*al**2*U))
Tstar=s.factor(T-U*(2*s.diff(S,U)*(be*W-al*U)+s.diff(S,V)*(be*W-al*U-al*h)/2))
pol=((2049*b**3-1265811*b**2-125530269*b+13773017391)*U**2
     +(877930*b**3-223450230*b**2+15099607470*b-278813483170)*U
     -2632000*b**3+355392000*b**2-17164968000*b+259077808000)
eq(Tstar.subs(V,-S.subs(V,0)/s.diff(S,V)),(4*(b-16)*pol/(6875*(139*b-10099)**2)).subs(b,k**2))
disc=410089*b**4-151883020*b**3+15649996542*b**2-548800678780*b+6222565899169
eq(s.discriminant(pol,U),100*(139*b-10099)**2*disc)
for m in range(11,27):
    assert pol.coeff(U,2).subs(b,m*m)!=0
    d=int(disc.subs(b,m*m))
    if m<=15:
        assert d<0
    else:
        assert isqrt(d)**2<d<(isqrt(d)+1)**2
for f in [pol.coeff(U,2),pol.coeff(U,1),pol.subs(U,16)]:
    assert all(v>0 for v in s.Poly(f.subs(b,b+729),b).all_coeffs())
print("All symbolic, sign, and discriminant checks passed.")

