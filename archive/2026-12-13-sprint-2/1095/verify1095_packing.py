"""Exact rational checks for 1095_packing.md. Python >=3.9. No third-party packages."""
from fractions import Fraction as Q
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Do not run with -O; this proof check uses assertions.")

def unit_log(x):
    """Enclose log(x), 1 <= x <= 2, using 2*atanh((x-1)/(x+1))."""
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    a = sum(2*z**(2*i+1)/(2*i+1) for i in range(12))
    return a, a+2*z**25/(25*(1-z*z))

LOG2=unit_log(Q(2))
def logs(x):
    assert 1 <= x
    h=0
    while x>2:
        x/=2
        h+=1
    l,u=unit_log(x)
    return l+h*LOG2[0],u+h*LOG2[1]

N=10000
D=128
B=10**18

def floor_b(x):
    return x.numerator*B//x.denominator

def ceil_b(x):
    return -floor_b(-x)

def integral_weight(i):
    """Enclose B times integral_{i/N}^{(i+1)/N} sum_{j>=1}(j+q)^-2 dq."""
    v=sum((B*N)//((j*N+i)*(j*N+i+1)) for j in range(1,D+1))
    return v + B//((D+1)*N+i+1), v+D+B//(D*N+i)+1

def A(q):
    if q <= Q(1,2):
        return q**3*(Q(2,3)-q)/(1-q)**4
    return Q(2,3)/(1-q)-1

def beta_check():
    # Truncate the saving series after 1000 terms, using the rigorous lower
    # tail 1/[4*(1000+3/2)] from an integral comparison.
    n=1000
    saving=sum(floor_b(Q(1,j)-2*logs(1+Q(1,2*j))[1]) for j in range(1,n+1))
    saving+=floor_b(Q(1,4*n+6))
    assert B-saving < 664350*B//10**6
    return B-saving

def integrals():
    # All arithmetic in this function is exact. cost and gain use scale B^2.
    gain=cost=0
    l12=logs(Q(12))[0]
    for i in range(27*N//100,87*N//100):
        a=Q(i,N)
        b=Q(i+1,N)
        low,high=integral_weight(i)
        g=floor_b(min(2*a,1)-Q(3,4))
        c=ceil_b(logs(1+12*A(b))[1]-Q(3,4)*l12)
        gain+=g*(low if g>=0 else high)
        cost+=c*(high if c>=0 else low)
    assert gain*10**6>77350*B**2
    assert cost*1000< -7*B**2
    return gain,cost

def fourth_moments():
    # Enumerate *every* pair sum on every interval length for small odd primes.
    count=0
    for p in [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]:
        for length in range(1,p):
            q=Q(p-length,p)
            vals=[0]*p
            for i in range(length):
                for j in range(length):
                    vals[(i+j)%p]+=1
            actual=Q(p*sum(v*v for v in vals),length**4)-1
            correction=min(q,1-q)/(3*(1-q)**4*p**2)
            assert actual==A(q)+correction
            count+=1
    return count

def puncture_checks():
    # Small exact CRT instance: H=(3,5,7,11), soft denominators 2 and 13.
    # Enumerate every translate of a length shorter than 1/(26*5*7*11).
    # A column is (a mod 26, h_3, h_5, h_7, h_11). Distinct points in
    # this window differ in all four hard symbols; each projection injects.
    primes=(3,5,7,11)
    L=26*prod(primes)
    rows=[None]*L
    for a in range(26):
        for h in product(*(range(p) for p in primes)):
            n=(a*(L//26)+sum(x*(L//p) for x,p in zip(h,primes)))%L
            assert rows[n] is None
            rows[n]=h
    for i in range(L):
        for j in range(4):
            assert len({rows[(i+b)%L][j] for b in range(3)})==3
    return L

if __name__=="__main__":
    beta=beta_check()
    gain,cost=integrals()
    print("beta upper (scale 10^18):",beta)
    print("gain lower (scale 10^36):",gain)
    print("packing cost upper (scale 10^36):",cost)
    print("rate upper (scale 10^36):",beta*B-gain)
    assert (beta*B-gain)*1000<587*B**2
    print("exact fourth moment cases:",fourth_moments())
    print("exact shifted CRT puncturings:",puncture_checks())
    print("PASS. Rational inequalities verified; the general argument is in 1095_packing.md.")
