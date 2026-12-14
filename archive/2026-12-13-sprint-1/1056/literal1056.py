# Requires Paulee314/erdos1056 chunk archive and the two mx15plus scans.
import subprocess, tarfile
A={2:11,3:17,4:23,5:71,6:71,7:599,8:599,9:3011,10:27901,11:52163,12:778699,13:2374649,14:10428007,15:34614961,16:169916011}
D={5:2,7:3}
def row(l):
    p,m=map(int,l.split()[:2])
    if m>=2: D[p]=m
with tarfile.open('cloud_chunks.tgz','r|gz') as t:
    for a in t:
        if a.isfile() and a.name.endswith('.txt'):
            for l in t.extractfile(a):
                if l.strip() and all(v.isdigit() for v in l.split()[:2]) and len(l.split())>=3: row(l)
for path in ('cloud_high.txt','mac_high.txt'):
    for l in open(path):
        if l.strip() and all(v.isdigit() for v in l.split()[:2]) and len(l.split())>=3: row(l)
for k,p in A.items():
    # If a positive-index value has k+1 hits it is already a conventional
    # witness, so before p only the hit count of residue 1 can matter.
    cand=sorted(t for t in D if t < p and D[t]>=k)
    stream=''.join(f'{t} {k}\n' for t in cand)
    out=subprocess.run(['./literal1056'],input=stream,text=True,check=True,capture_output=True).stdout.strip()
    print(k,p,len(cand),out or 'same as conventional',flush=True)
