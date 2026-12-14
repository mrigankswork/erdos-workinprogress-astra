"""Optional upper bound 38 on 13 points, after the verify_12.py proof.
No input graph files; only change to the C++ search is raising its array limit.
"""
from collections import Counter
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile

from verify_11 import check, tab


def main():
    P = [(0, 0, 0)] + [tuple(0 if i == k else (a if i == (k+1)%3 else b)
                              for i in range(3))
                      for k in range(3) for a in (-1, 1) for b in (-1, 1)]
    lower = Counter(sum((u-v)**2 for u,v in zip(X,Y)) for X,Y in combinations(P,2))
    if len(P) != 13 or min(lower) != 2 or lower[2] != 36:
        raise AssertionError(lower)
    print('Twice squared distances at the lower witness:', dict(sorted(lower.items())))
    src = Path(__file__).resolve().with_name('gen12.cpp').read_text()
    if src.count('constexpr int MAXN=12;') != 1:
        raise AssertionError('Unexpected generator version')
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'gen13'
        cpp = Path(tmp)/'gen13.cpp'
        cpp.write_text(src.replace('constexpr int MAXN=12;', 'constexpr int MAXN=13;'))
        subprocess.run(['g++', '-std=c++17', '-O3', str(cpp), '-o', str(exe)], check=True)
        result = subprocess.run([str(exe), '13', '39', '6'], check=True,
                                text=True, capture_output=True)
    print(result.stderr.strip())
    lines = result.stdout.splitlines()
    if (len(lines) != 717 or not result.stderr.startswith('6,'*13)
        or len(result.stderr.splitlines()) != 1 or not result.stderr.strip().endswith('survivors 717')):
        raise AssertionError('Generation error')
    T = tab(8)
    counts = Counter()
    for line in lines:
        A = tuple(map(int, line.split()))
        if (len(A) != 13 or any(a.bit_count() != 6 or a >> i & 1 or not 0 <= a < 8192
                                  for i,a in enumerate(A))
            or any(A[i] >> j & 1 != A[j] >> i & 1 for i,j in combinations(range(13),2))):
            raise AssertionError(('Invalid graph', A))
        if all(A[i] >> j & 1 or (A[i]&A[j]).bit_count() >= 3
               for i,j in combinations(range(13),2)):
            counts['Jung + kissing number'] += 1
        else:
            possible, nodes = check(A, 8, T)
            if possible:
                raise AssertionError(('Unexcluded graph', A))
            counts[nodes] += 1
    print('All 717 excluded:', dict(counts))


if __name__ == '__main__':
    main()
