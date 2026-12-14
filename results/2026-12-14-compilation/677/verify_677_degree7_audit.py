"""Independent coarse replay for H=7 without the quadratic-window filter."""
from math import prod, lcm

# From e_p=floor(log_p k)-v_p(k); obtain possible dth powers by direct divisors.
def classes(H):
    for k in range(7, 10*H+1):
        J=lcm(*range(1,k+1))//k
        seen=set()
        for d in reversed(range(2,11)):
            if k%d or k//d>H or 2**d>=k: continue
            # A number w with w^d|J has each prime exponent bounded by e_p//d.
            roots=[1]
            for p in range(2,k+1):
                if any(p%i==0 for i in range(2,p)):continue
                powers=[1]
                while J%(p*powers[-1])**d==0:powers.append(p*powers[-1])
                roots=[a*b for a in roots for b in powers]
            for u in roots:
                for v in roots:
                    if u<=v or any(u%i==v%i==0 for i in range(2,v+1)):continue
                    if (u**d,v**d) in seen: continue
                    seen.add((u**d,v**d))
                    yield k,u,v,d

def audit(k,u,v,d):
    h=k//d
    cap=k+2*k*u*(2*k*d)**h
    s=2**(2*cap.bit_length()+48)
    lo,hi=s,2*s
    while hi-lo>1:
        z=(lo+hi)//2
        if z**h *v<=u*s**h:lo=z
        else:hi=z
    R=lo
    assert 2**h*u<3**h*v
    p,p0=1,0
    Q,Q0=0,1
    f,g=R,s
    L=2**((2*k).bit_length())
    count=0
    while L<cap:
        while (f//g*Q+Q0)*k<=L:
            p,p0=f//g*p+p0,p
            Q,Q0=f//g*Q+Q0,Q
            f,g=g,f%g
        assert Q>=1 and Q*k<=L and abs(p*s-Q*R)*L<=s*k
        for z in range(-3*k,3*k+1):
            x0=L+(pow(p,-1,Q)*z-L)%Q
            for x in range(x0,2*L,Q):
                if x<=4*k or x%2==k%2:continue
                y=(x*p-z)//Q
                if y<x+2*k or y%2==k%2:continue
                if abs(R*x-s*y)*x>k*k*s:continue
                count+=1
                assert v**d*prod(range(y-k+1,y+k+1,2))!=u**d*prod(range(x-k+1,x+k+1,2))
        L*=2
    return count

if __name__=='__main__':
    data=list(classes(7))
    total=sum(audit(*entry) for entry in data)
    print('H=7 classes=%d exact_products=%d roots=0'%(len(data),total))
    assert len(data)==13 and total==53686
