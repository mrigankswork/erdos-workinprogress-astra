"""Exact checker for reciprocal obstruction at k=8. Python 3.10+, SymPy.
Run with assertions enabled. Each pair (i,j,w) contributes to the
six sums of Hilbert symbols indexed by the set bits of w.
Negative j=-1,-2,-3,-5,-7 names constants -1,2,3,5,7 respectively.
"""
from fractions import Fraction as F
from math import gcd,prod,isqrt
from itertools import product
from functools import cache
import sympy as s
assert __debug__
def val(x):return x*(x-1)*(x-3)*(x-6)
def der(x):return ((4*x-30)*x+54)*x-18
def tay(x):return val(x),der(x),6*x*x-30*x+27,4*x-10,1
const={-1:-1,-2:2,-3:3,-5:5,-7:7}
def square(x):
 return x>=0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator
def leading(r,U,V,line):
 a,b,c=line
 if w:=a*U+b*V+c:return 0,w
 if b==0:return 1,F(a)
 m=F(-a,b)
 for i in range(1,5):
  w=tay(V)[i]*m**i-r*tay(U)[i]
  if w:return i,-b*w/der(V)
 raise ValueError
def check_horizontal(r,L,S):
 x=s.symbols('x')
 pts=set();qnum=0
 for i,(a,b,c) in L.items():
  assert gcd(a,b,c)==1
  if not b:
   u=F(-c,a);assert val(u)==0
   pts.update((u,F(y)) for y in (0,1,3,6))
   continue
  m,d=F(-a,b),F(-c,b)
  f=s.Poly(val(m*x+d)-r*val(x),x,domain=s.QQ)
  assert f.degree()==4
  for g,e in f.factor_list()[1]:
   if g.degree()==1:
    u=-F(g.monic().all_coeffs()[1])
    pts.add((u,m*u+d));continue
   assert g.degree()==2 and e==1
   qnum+=1
   _,h,j=map(F,g.monic().all_coeffs())
   D=h*h-4*j
   assert not square(D) and D
   qmul=lambda q,w:(q[0]*w[0]+D*q[1]*w[1],q[0]*w[1]+q[1]*w[0])
   def isq(q):
    u,v=q
    if not v:return square(u) or square(u/D)
    N=u*u-D*v*v
    if not square(N):return False
    n=F(isqrt(N.numerator),isqrt(N.denominator))
    return square((u+n)/2) or square((u-n)/2)
   def qval(A,B,C):
    k=A+B*m
    return (B*d+C-k*h/2,k/2)
   t={v:qval(*line)for v,line in L.items()}
   t.update({v:(F(w),F(0))for v,w in const.items()})
   assert t[i]==(0,0) and all(t[v]!=(0,0) for v in t if v!=i)
   u,v=qval(8,0,1),qval(0,8,1)
   assert u!=(0,0) and v!=(0,0)
   for bit in range(6):
    z=(F(1),F(0))
    for k,l,w in S:
     if w>>bit&1 and i in (k,l):
      z=qmul(z,t[l if i==k else k])
    assert any(isq(z0)for z0 in (z,qmul(z,u),qmul(z,v),qmul(qmul(z,u),v))), (i,bit)
 for u,v in pts:
  assert val(v)==r*val(u) and der(v) and (8*u+1)*(8*v+1)
  t={i:leading(r,u,v,line)for i,line in L.items()}
  t.update({k:(0,F(z)) for k,z in const.items()})
  for bit in range(6):
   w=F(1)
   for i,j,g in S:
    if not(g>>bit&1):continue
    a,h=t[i];b,k=t[j]
    w*=(-1)**(a*b)*(k if a%2 else 1)*(h if b%2 else 1)
   assert any(square(w*e)for e in (1,8*u+1,8*v+1,(8*u+1)*(8*v+1))), (u,v,bit)
 print('horizontal',len(pts),'rational',qnum,'quadratic')
 return pts
def vp(t,p):
 if not t:return 10**6
 a,b=t.numerator,t.denominator
 e=0
 while a%p==0:e+=1;a//=p
 while b%p==0:e-=1;b//=p
 return e
def hbit(x,p):
 assert x
 if p==-1:return int(x<0)
 a,b=x.numerator,x.denominator
 e=0
 while a%p==0:e^=1;a//=p
 while b%p==0:e^=1;b//=p
 if p==2:
  t=a*b%8
  return e,((t-1)//2)&1,((t*t-1)//8)&1
 return e,int(pow((a*b)%p,(p-1)//2,p)==p-1)
def hil(x,y,p):
 if p==-1:return x*y
 if p==2:return x[0]*y[2]^x[1]*y[1]^x[2]*y[0]
 return ((p-1)//2%2)*x[0]*y[0]^x[1]*y[0]^x[0]*y[1]
def bits(t,S,p):
 T={i:hbit(v,p)for i,v in t.items()}
 T.update({i:hbit(v,p)for i,v in const.items()})
 out=0
 for i,j,c in S:
  if hil(T[i],T[j],p):out^=c
 return out
def local(p,r,L,S,pts):
 a,b=r.denominator,r.numerator
 def U(n):return (n+4)*(n+5)//2
 def defect(n):return max(0,sum((n+i)%p==0 for i in range(1,9))-1)
 starts={(i,j)for i,j in product((0,1),repeat=2)} if p==2 else {
  (U(n)%p,U(m)%p)for n,m in product(range(p),repeat=2)
  if defect(m)-defect(n)==vp(r,p)}
 reps=(1,3,5,7,2,6,10,14) if p==2 else (1,p,{3:2,5:2,7:3}[p],{3:2,5:2,7:3}[p]*p)
 K=3 if p==2 else 1
 stats=[0,0,0,0,0]
 out=set()
 @cache
 def at(u,v,line):return leading(r,u,v,line)
 def near(u,v,e,tmp):
  if min(vp(x-u,p),vp(y-v,p))<e:return False
  # Verify constant ratios by Taylor expansion along each uncertain line.
  for i in tmp:
   A,B,C=L[i]
   if A*u+B*v+C:return False
   if B==0:continue
   m=F(-A,B)
   if e+min(0,vp(m,p))<vp(der(v),p)+K:return False
   h,lc=at(u,v,L[i])
   lead=vp(tay(v)[h]*m**h-r*tay(u)[h],p)
   for d in range(h+1,5):
    if vp(tay(v)[d]*m**d-r*tay(u)[d],p)+(d-h)*e<lead+K:return False
  return True
 todo=[(u,v,1,p)for u,v in starts]
 while todo:
  x,y,e,d=todo.pop()
  if e>26:raise ValueError('depth',p,x,y,e)
  stats[0]+=1;stats[1]=max(e,stats[1])
  # For U=x+d*u, V=y+d*v, if all nonconstant terms vanish to
  # a strictly higher p-adic order than the constant, no root.
  fx=tay(x);fy=tay(y);z=a*fy[0]-b*fx[0]
  if z%d:continue
  if z and all(b*fx[j]*d**j%(p**(1+vp(z,p)))==a*fy[j]*d**j%(p**(1+vp(z,p)))==0 for j in range(1,5)):continue
  if p!=2 and any(t%d and (vp(t,p)%2 or hbit(t,p)[1])for t in (8*x+1,8*y+1)):continue
  t={i:A*x+B*y+C for i,(A,B,C)in L.items()}
  tmp=[i for i,z in t.items()if vp(z,p)>e-K]
  if not tmp:
   out.add(bits(t,S,p));stats[2]+=1;continue
  if len(tmp)==1:
   i=tmp[0]
   ys={bits({**t,i:w},S,p)for w in reps}
   if len(ys)==1:
    out.update(ys);stats[3]+=1;continue
  if len(tmp)>=2:
   uv=next(((u,v)for u,v in pts if near(u,v,e,tmp)),None)
   if uv:
    u,v=uv
    for w in reps:
     for i in tmp:
      h,c=at(u,v,L[i]);t[i]=c*w**h
     out.add(bits(t,S,p))
    stats[4]+=1;continue
  todo.extend((x+i*d,y+j*d,e+1,p*d)for i,j in product(range(p),repeat=2))
 print('p',p,sorted(out),'nodes,depth,plain,single,joint',stats)
 return out
def real(r,L,S):
 a,b=r.denominator,r.numerator
 # F rises strictly above 6. If n<50, V<2U+6<3000 so m<=100.
 U=lambda n:(n+4)*(n+5)//2
 assert 2*U(49)+6<3000<U(101)
 assert all(a*val(U(m))!=b*val(U(n))for n in range(50)for m in range(n+8,101))
 # rho*(U-6) < V < rho*U+6, rho=r**(1/4)
 assert U(50)>1000
 lo,hi=(F(141,100),F(145,100)) if r==F(21,5) else (F(195,100),F(199,100))
 assert (lo/F(994,1000))**4<r<(hi-F(6,1000))**4
 signs={}
 for i,(A,B,C)in L.items():
  q=[A+B*x+C*y for x,y in product((lo,hi),(F(0),F(1,1000)))]
  assert max(q)<0 or min(q)>0
  signs[i]=q[0]
 return bits(signs,S,-1)
def check_reduction(r):
 a,b=r.denominator,r.numerator
 t=s.symbols('t')
 D=lambda t:(4096*t-11025)*(16*t**3+567*t**2-3402*t-18225)
 G=s.Poly(D(val(t)),t,domain=s.ZZ)
 assert G.rem(s.Poly((8*t+1)*der(t)**2,t,domain=s.ZZ)).is_zero
 R=abs(int(s.resultant(D(t),s.cancel(a**4*D(r*t)),t)))
 assert R and 0<r<16
 for p in (2,3,5,7):
  while R%p==0:R//=p
 factors={
  F(21,5):(159403,199457,352739,229781,128328220597),
  F(15):(13,97,137,181,1249,521753,2648123,33024620843),
 }[r]
 assert len(set(factors))==len(factors) and prod(factors)==R
 for q in factors:
  assert q%2 and all(q%d for d in range(3,isqrt(q)+1,2))
 # A line V=mU+d on the special fibre would have m^4=r.
 # After translating by 5/2, its intercept must be 0; then
 # the nonzero constant 105/16 excludes r!=1 modulo p>7.
 assert val(F(5,2))==F(105,16)
 assert not any(p>7 for p in s.factorint(a*b*(b-a)))
 print('residual resultant primes',factors)
DATA={
F(21,5):({0: (21, -5, 0), 1: (1, 0, 0), 2: (0, 1, 0), 3: (1, -1, 0), 4: (3, -1, 0), 5: (6, -1, 0), 9: (1, -2, 0), 11: (1, 1, -1), 12: (0, 1, -1), 24: (0, 1, -3), 25: (3, -1, 3), 28: (1, -1, 3), 30: (1, 3, -9), 35: (3, 1, -6), 36: (0, 1, -6), 39: (1, 1, -6), 43: (1, 0, -1), 46: (3, -1, -3), 48: (3, -5, -3), 57: (1, 1, -4), 63: (3, 1, -9), 67: (1, 1, -7), 70: (1, 0, -3), 72: (1, -1, -3), 83: (1, 1, -9)},[
(1,-2,1),(2,-1,13),(2,-2,61),(3,-1,61),(11,-2,33),(11,-3,1),(11,-7,1),
(24,-2,33),(36,-1,53),(43,-1,19),(57,-1,3),(57,-2,7),(70,-1,31),(70,-2,17),(0,12,47),(0,43,15),(0,57,7),(0,67,47),(1,12,47),
(1,57,7),(1,67,41),(2,57,7),(2,67,41),(3,11,1),(11,24,1),(11,36,1),(0,-1,10),(0,-2,38),(0,-7,2),(1,-1,62),(1,-7,22),
(2,-3,54),(2,-7,14),(3,-2,58),(4,-3,62),(4,-7,2),(12,-2,22),(12,-5,2),(24,-1,30),(24,-3,34),(24,-7,42),(30,-3,2),(30,-5,30),
(35,-1,58),(35,-2,34),(35,-3,18),(35,-5,14),(35,-7,26),(36,-2,10),(36,-5,14),(39,-2,2),(39,-5,2),(46,-2,62),(46,-3,62),
(67,-5,6),(70,-5,2),(72,-1,38),(72,-7,26),(0,2,2),(0,4,38),(1,25,38),(1,35,30),(1,39,6),(2,25,38),(2,30,18),(2,39,14),
(2,46,62),(2,70,2),(3,24,50),(3,30,30),(3,46,62),(4,12,6),(4,24,26),(4,67,6),(4,70,22),(4,72,18),(39,46,2),(0,-3,36),
(1,-5,60),
(2,-5,36),(3,-7,4),(4,-1,20),(4,-2,36),(39,-7,36),(43,-3,20),(43,-5,36),(46,-5,60),(57,-3,4),(63,-1,28),(63,-3,28),
(63,-5,4),(72,-2,20),(0,3,12),(1,24,4),(1,46,60),(1,63,28),(2,43,52),(2,72,28),(3,12,36),(3,36,44),(3,57,4),(3,63,4),
(4,35,4),
(4,39,36),(4,43,44),(30,57,4),(0,-5,40),(9,-2,24),(12,-1,8),(12,-7,56),(30,-1,8),(30,-7,24),(36,-3,8),(36,-7,40),
(39,-1,56),(43,-7,40),(63,-2,24),(70,-3,40),(70,-7,56),(0,1,40),(0,9,24),(0,24,8),(0,36,56),(0,63,24),(0,70,40),(9,30,24),
(9,39,24),(9,43,24),(9,63,24),(36,72,8),(1,-3,16),(3,-5,48),(4,-5,16),(12,-3,16),(30,-2,16),(48,-3,16),(48,-5,16),
(83,-1,48),
(83,-2,16),(83,-5,16),(83,-7,48),(0,83,16),(2,35,48),(3,70,48),(3,83,48),(4,36,16),(4,83,48),(30,70,16),(3,-3,32),
(5,-1,32),(5,-3,32),(5,-5,32),(11,-1,32),(11,-5,32),(24,-5,32),(28,-2,32),(28,-5,32),(28,-7,32),(72,-5,32),(1,28,32),
(1,72,32),(2,11,32),(2,28,32),(4,28,32),(5,11,32),(5,12,32),(5,28,32),(5,70,32),(35,83,32)]),
F(15):({0: (15, -1, 0), 1: (1, 0, 0), 2: (0, 1, 0), 3: (1, -1, 0), 4: (3, -1, 0), 5: (6, -1, 0), 7: (2, -1, 0), 11: (1, 1, -1), 12: (0, 1, -1), 22: (3, 1, -3), 24: (0, 1, -3), 25: (3, -1, 3), 26: (1, 1, -3), 28: (1, -1, 3), 32: (3, 1, -6), 35: (0, 1, -6), 38: (1, 1, -6), 42: (1, 0, -1), 44: (3, -2, -3), 55: (3, 2, -9), 56: (1, 1, -4), 61: (5, -3, 13), 62: (3, 1, -9), 66: (1, 1, -7), 69: (1, 0, -3), 71: (1, -1, -3), 77: (15, -1, -42), 88: (5, -2, -15)},[
(1,-2,5),(2,-1,37),(2,-2,51),(3,-1,13),(11,-3,1),
(11,-5,1),(11,-7,1),(12,-2,37),(12,-7,3),(24,-2,19),(35,-1,45),(42,-1,63),(42,-2,59),(42,-7,1),(56,-1,33),(56,-7,33),
(66,-2,1),
(66,-7,1),(69,-1,1),(69,-2,7),(0,12,1),(0,42,5),(0,56,33),(0,66,1),(1,12,1),(1,56,33),(1,66,1),(2,56,33),(2,66,1),
(3,11,1),(11,24,3),(11,35,1),(0,-1,58),(0,-2,22),(0,-7,50),(1,-1,26),(1,-7,2),(2,-3,26),(2,-5,54),(3,-2,14),(3,-3,62),
(3,-5,6),
(5,-1,30),(5,-2,58),(5,-7,2),(11,-1,2),(11,-2,2),(26,-1,2),(26,-7,2),(35,-2,62),(35,-5,6),(35,-7,34),(38,-2,54),
(38,-5,6),(42,-3,26),(42,-5,34),(55,-2,30),(55,-3,30),(55,-5,30),(61,-1,10),(61,-2,2),(61,-3,10),(61,-7,10),(62,-1,34),
(62,-3,38),(62,-7,58),(69,-7,34),(77,-1,6),(77,-3,6),(77,-7,6),(0,1,34),(0,3,50),(1,26,2),(1,38,14),(2,26,2),(2,69,30),
(2,77,6),
(3,12,2),(3,26,2),(3,38,54),(3,55,30),(3,61,10),(3,62,58),(3,77,6),(5,12,2),(5,38,2),(5,55,30),(5,61,2),(5,62,58),
(5,69,2),(11,61,2),(61,69,2),(0,-5,28),(1,-5,52),(3,-7,36),(4,-2,44),(5,-3,36),(12,-5,4),(24,-5,4),(28,-3,28),(32,-1,28),
(35,-3,52),(38,-1,36),(62,-2,28),(69,-5,4),(88,-1,12),(88,-2,12),(0,2,28),(1,32,60),(1,62,4),(2,28,12),(2,32,28),(2,88,12),
(3,24,4),(3,32,12),(3,35,52),(3,42,20),(3,88,12),(4,24,36),(4,32,44),(5,28,28),(12,62,4),(4,-1,40),(4,-5,56),(7,-2,24),
(7,-5,8),(22,-1,56),(22,-3,56),(44,-2,40),(61,-5,8),(0,4,40),(1,7,8),(2,22,56),(2,42,24),(2,61,8),(3,22,56),(4,42,8),
(4,44,40),(5,35,56),(7,24,8),(7,44,40),(7,61,8),(38,61,8),(0,-3,16),(7,-1,48),(7,-3,16),(24,-1,16),(24,-7,48),(28,-2,16),
(32,-3,16),(32,-5,16),(32,-7,16),(38,-3,16),(71,-1,48),(71,-2,48),(71,-5,48),(71,-7,48),(88,-3,16),(88,-7,16),(1,24,16),
(1,28,16),(1,71,16),(2,71,48),(3,69,48),(4,69,16),(4,71,16),(7,32,16),(7,38,16),(7,88,16),(1,-3,32),(4,-3,32),(24,-3,32),
(25,-5,32),(25,-7,32),(32,-2,32),(38,-7,32),(69,-3,32),(0,35,32),(0,69,32),(1,25,32),(2,25,32),(3,25,32),(7,25,32),
(12,71,32),(35,71,32)]),
}
for r,(L,S) in DATA.items():
 print('ratio',r)
 check_reduction(r)
 pts=check_horizontal(r,L,S)
 T={0}
 for p in (2,3,5,7):
  B=local(p,r,L,S,pts)
  T={x^y for x,y in product(T,B)}
 z=real(r,L,S)
 print("real",z,"finite",sorted(T),"compatible",z in T)
 assert z not in T
print('PASS')
