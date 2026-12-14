"""Replay the producer's grouped exact method. No precision rounding."""
from pathlib import Path
from csv import DictReader
from sys import argv
def V(n):return n-n.bit_count()
def get(a):
    if a%2:raise ValueError('even starts only')
    def odd(x):return x//(x&-x)
    u=1
    for n in range(2,a+1):u*=odd(n)
    residual={0}
    n=a
    while n < a+20000:
        unext=u*(n+1)
        offsets=[u,u+unext] if n==a else [0,u,unext,u+unext]
        vals={r+b for r in residual for b in offsets}
        d=V(n+2)-V(n)
        residual={r>>d for r in vals if not r&((1<<d)-1)}
        if not residual:return V(n)+max((r&-r).bit_length()-1 for r in vals)
        u=unext*odd(n+2)
        n+=2
    raise RuntimeError('no finite certification in work cap')
rr=list(DictReader(open(argv[1] if len(argv)>1 else Path(__file__).with_name('even_258_512.csv'))))
for r in rr: assert get(int(r['a']))==int(r['f']),r
print(len(rr), 'paired exact replays passed')
