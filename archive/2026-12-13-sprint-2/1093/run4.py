from fractions import Fraction as F
from math import ceil
from subprocess import run
from sys import argv
def d(h,x):
    return min(max(x/a,(1-x)/(h-a)) for a in {max(1,int(h*x)),min(h-1,1+int(h*x))})-F(1,h)
H=int(argv[1]); w=[F(1,7),F(1,3),F(2,5),F(1,2)]
s=sum(min(d(i,x) for x in w) for i in range(2,H+1))
print(H, float(s),ceil(s*10**12),flush=True)
run(['./grid4_exact',str(H),str(ceil(s*10**12))],check=True)
