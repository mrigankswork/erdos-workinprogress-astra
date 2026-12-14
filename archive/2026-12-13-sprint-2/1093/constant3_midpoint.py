"""Independent outward interval for D*: integer floors + midpoint rule with a convexity bound."""
from fractions import Fraction as Q
from math import floor,ceil
S=10**26; cutoff=10**6
lo=hi=0
for r in range(2,32):
    # Compute W directly from its three phases, without a table.
    w=min(min(Q(r*a%b,a),Q(b-r*a%b,b-a)) for a,b in ((1,3),(2,5),(1,2)))
    if not w: continue
    p,q=w.as_integer_ratio()
    b=r
    while b<=cutoff:
        v,t=divmod(S*p,b*(q*b-p))
        lo+=v
        hi+=v+(t!=0)
        b+=30
    # f(x)=1/(x-w)-1/x has 0 <= f''(x) <= 6w/(x-1)^4.
    # Integral over 30-long interval centered at m, divided by 30, exceeds
    # f(m) by at most 30^2/24 sup f''. Bound sum of errors by an integral.
    u=w/(b-15)
    I=(u+u*u/2+u**3/3)/30
    rem=u**4/(120*(1-u))
    err=225*w*(Q(1,(b-16)**4)+Q(1,90*(b-16)**3))
    lo+=floor(S*(I-err))
    hi+=ceil(S*(I+rem))
if not 0<lo<hi<S:raise ArithmeticError()
for label,a,b in [('D*',lo,hi),('C3',S-hi,S-lo),('C3/3',(S-hi)//3,-((lo-S)//3))]:
    print(f'{label} in [0.{a:026d}, 0.{b:026d}]')
