#!/usr/bin/env python3
"""Run from this directory with Python 3.10+. No dependencies.
check.py [--negative ./independent] [--prior 76_120.csv]
The first option also recomputes all strict lower-range exclusions.
"""
import argparse, csv, hashlib, math, random, subprocess
from pathlib import Path

def verify(condition, details):
    if not condition: raise RuntimeError(details)

def read(f,lo,hi):
    rows=list(csv.reader(Path(f).read_text().splitlines()))
    verify(len(rows)==hi-lo+1,(f,len(rows)))
    out={}
    for k0,row in enumerate(rows,lo):
        k,n,e,count,cap,passes=map(int,row)
        verify(k==k0 and 2*k<=n<=cap and 0<=e<k and count>=1 and passes>=1,row)
        out[k]=n,e
    return out

def exact(n,k):
    c=math.comb(n,k)
    return [j for j in range(k) if c%(n-j)]

def periodic(n,k):
    failed=set()
    for p in range(2,k+1):
        if any(p%d==0 for d in range(2,math.isqrt(p)+1)):continue
        a,v=0,0
        t=k
        while t>=p:
            t//=p
            a+=1
            v+=t
        lengths=[sum((n-j)%p**s==0 for s in range(1,2*a+1)) for j in range(k)]
        threshold=sum(lengths)-v
        failed.update(j for j,L in enumerate(lengths) if L>threshold)
    return sorted(failed)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--negative')
    ap.add_argument('--prior')
    args=ap.parse_args()
    verify(hashlib.sha256(Path('independent.cpp').read_bytes()).hexdigest()==Path('frozen.sha256').read_text().split()[0],'source has changed')
    rows=read('audit_2_120.csv',2,120)
    rows.update(read('extension_121_150.csv',121,150))
    selected=[tuple(map(int,line.split(','))) for line in Path('audit5.csv').read_text().splitlines()]
    verify([k for k,*_ in selected]==[76,100,118,119,120],'sample indices')
    verify(all(rows[k]==(n,e) for k,n,e,*_ in selected),'sample mismatch')
    print('Frozen source and five standalone minima agree with the table.',flush=True)
    for k,(n,e) in rows.items():
        verify(exact(n,k)==[e],(k,n,e))
        verify(periodic(n,k)==[e],(k,n,e,'capped valuation witness'))
        if k<=18:
            verify(all(len(exact(m,k))!=1 for m in range(2*k,n)),(k,n,'lower witness'))
    print(len(rows),'witnesses verified by exact binomial arithmetic; brute-force minima through 18.',flush=True)
    rng=random.Random(1063)
    for t in range(1000):
        k=rng.randint(2,150)
        n=rng.randrange(2*k,10**28)
        x,y=exact(n,k),periodic(n,k)
        verify(x==y,(n,k,x,y))
    print('1000 additional direct versus truncated-product failure sets agree.',flush=True)
    if args.prior:
        previous={int(k):(int(n),int(e)) for k,n,e,*_ in csv.reader(Path(args.prior).read_text().splitlines())}
        verify(set(previous)==set(range(76,121)), 'prior coverage')
        verify(all(rows[k]==v for k,v in previous.items()),'prior mismatch')
        print('All 45 previously reported minima and exceptions (k=76..120) agree.',flush=True)
    if args.negative:
        results=[]
        for k,(n,e) in rows.items():
            spec=[args.negative,str(k),str(k),str(n-1)]
            line=subprocess.check_output(spec,text=True).strip()
            a,b,c,d,f,g=line.split(',')
            verify((int(a),b,int(c),int(f),int(g))==(k,'NA',-1,n-1,1),line)
            results.append(line)
            if k%25==0:print('Negative range verified through k='+str(k),flush=True)
        Path('negative.csv').write_text('\n'.join(results)+'\n')
        print('All 149 strict lower-range replays returned no witness.',flush=True)
if __name__=='__main__':main()

