from fractions import Fraction as F
from math import floor,ceil
from decimal import Decimal as D
S=10**19
H=1_000_000
w={1:6,7:2,11:3,13:3,17:2,19:4,23:3,29:3}
def tent(a,b,h):
    f=F(h*a%b,b);z=F(a,b)
    return min(f/z,(1-f)/(1-z))
assert all(F(w.get(h%30,0),6)==min(tent(1,3,h),tent(2,5,h),tent(1,2,h)) for h in range(1,31))
L=U=0
for r,a in w.items():
    for h in range(r+30*(r<2),H+1,30):
        n,d=S*a,h*(6*h-a)
        L+=n//d
        U+=-(-n//d)
    b=H+1+(r-H-1)%30
    L+=floor(S*F(a,6*30*b))
    U+=ceil(S*F(a,6)*(F(1,(b-1)**2)+F(1,30*(b-1))))
print('D interval:',D(L)/S,D(U)/S)
print('triplet LCM log coefficient:',D(S-U)/S,D(S-L)/S)
print('deficiency >= 3 coefficient:',D(S-U)/(3*S),D(S-L)/(3*S))
