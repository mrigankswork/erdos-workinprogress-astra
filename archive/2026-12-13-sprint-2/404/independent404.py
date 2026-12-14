"""Independent direct exact precision decision: do not use normalized carries."""
from pathlib import Path
from sys import argv
import csv
def valuation(n):
    return n-n.bit_count()
def can(a,t):
    if t==0:return True
    mask=(1<<t)-1
    factorial=1
    for n in range(2,a+1):
        factorial=factorial*n&mask
    states={factorial}
    for n in range(a+1,a+t+10):
        if 0 in states: return True
        lower=valuation(n)
        if lower>=t:return False
        # Every unprocessed factorial is divisible by 2^lower, so
        # no other partial sum can possibly reach 0 modulo 2^t.
        filtermask=(1<<lower)-1
        states={v for v in states if not v&filtermask}
        if not states: return False
        factorial=factorial*n&mask
        states|={(v+factorial)&mask for v in states}
    raise RuntimeError((a,t))
if __name__=='__main__':
    data=[]
    for row in csv.reader(open(argv[1])):
        if len(row)>=2 and row[0].isdecimal() and row[1].isdecimal():data.append((int(row[0]),int(row[1])))
    if len(argv)==4:data=[(a,k) for a,k in data if int(argv[2])<=a<=int(argv[3])]
    if not data:raise RuntimeError('empty input')
    for a,k in data:
        assert can(a,k) and not can(a,k+1),(a,k)
        print(a,k,flush=True)
    print(f'{len(data)} exact direct residue comparisons passed')
