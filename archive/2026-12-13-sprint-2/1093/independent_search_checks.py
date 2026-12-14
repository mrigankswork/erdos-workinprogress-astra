"""Extra audit, NOT a replacement for the full meet-in-the-middle run.
Re-generate the small rows from all divisors of k*C(k-1,i), not pruned by
simultaneous low digits. Test by Legendre residues, without the original sieve.
"""
from math import comb, isqrt, prod
from fractions import Fraction as Q
def verify_partial_fractions():
    # The difference after clearing denominators is a polynomial of degree <=25.
    for j in range(1,31):
        t=Q(j,31)
        a=2*(t**11-t**13+t**8-t**9)/(1-t**12)
        b=2*t-(2*t-1)/(6*(t*t-t+1))-(2*t+1)/(2*(t*t+t+1))-(3*t-1)/(3*(t*t+1))-(t*t+1)/(3*(t**4-t*t+1))+1/(3*(t+1))
        if a!=b:raise ArithmeticError()
    print("partial fractions: 30 exact evaluations, cleared numerator degree <= 25")
def divisors(fac,index=0):
    if index==len(fac):
        yield 1; return
    a,b=fac[index]
    for r in divisors(fac,index+1):
        for _ in range(b+1):
            yield r; r*=a
def main():
    rows=small=divs=hits=tests=0
    for k in range(201,226):
        P=[p for p in range(2,k+1) if all(p%j for j in range(2,isqrt(p)+1))]
        tasks=[]
        for p in P:
            q=p
            while q<=k:
                tasks.append((q,k%q,p));q*=p
        tasks.sort(key=lambda t:Q(t[1],t[0]), reverse=True)
        gates=[(a,b) for (a,b,p) in tasks if b]
        for i in range(k):
            rows+=1
            vals={p:0 for p in P}
            for q,r,p in tasks:vals[p]+=int(i%q>=r)
            fac=[(p,a) for p,a in vals.items() if a]
            if prod(p**a for p,a in fac)!=k*comb(k-1,i):raise AssertionError((k,i))
            cnt=prod(a+1 for p,a in fac)
            if cnt>100000:continue
            small+=1;actual=0
            for m in divisors(fac):
                actual+=1
                n=m+i
                if n<2*k:continue
                tests+=1
                for q,r in gates:
                    if n%q<r:break
                else:hits+=1
            if actual!=cnt:raise AssertionError((k,i))
            divs+=actual
    print('independent valuation identities',rows)
    print('small rows fully tested',small,'larger factor-box divisors',divs,'tested n>=2k',tests,'hits',hits)
    if hits:raise AssertionError()
if __name__=='__main__':
    verify_partial_fractions()
    main()
