"""Reproduce the 10-, 11- and 12-ball certificates. Python 3.10+, g++ C++17.
With --ascending, also rerun the 12-vertex search in the opposite degree order.
"""
import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path
import subprocess
import sys
import tempfile

from verify_1084 import gen, valid, circ, hints
from verify_11 import canon, tab, check, run as run11

HERE = Path(__file__).resolve().parent


def generate(exe, n, m, delta):
    result = subprocess.run([str(exe), str(n), str(m), str(delta)],
                            capture_output=True, check=True, text=True)
    report = result.stderr.strip().splitlines()
    sequences = [tuple(map(int, s.split(' cumulative')[0].rstrip(',').split(',')))
                 for s in report]
    if sequences != list(gen(n, 2*m, delta)):
        raise AssertionError('Degree sequence count or order mismatch')
    arrays = set()
    rows = result.stdout.splitlines()
    for s in rows:
        A = tuple(map(int, s.split()))
        degrees = [a.bit_count() for a in A]
        if (len(A) != n or min(degrees) < delta or sum(degrees) != 2*m
            or any(not 0 <= a < 1 << n or a >> i & 1 for i,a in enumerate(A))
            or any((A[i] >> j & 1) != (A[j] >> i & 1)
                   for i,j in combinations(range(n), 2))):
            raise AssertionError(('Invalid graph', A))
        if not (valid(A) and circ(A) and hints(A) == 'other'):
            raise AssertionError(('Mismatch with Python filters', A))
        arrays.add(canon(A))
    if len(rows) != int(report[-1].split()[-1]):
        raise AssertionError('Truncated graph output')
    print(n, 'vertices;', len(sequences), 'degree sequences;', report[-1],
          '; relabeled arrays', len(arrays), flush=True)
    return arrays, len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ascending', action='store_true')
    args = parser.parse_args()
    subprocess.run([sys.executable, str(HERE/'verify_1084.py')], check=True)
    old = run11()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'gen12'
        build = ['g++', '-std=c++17', '-O3', str(HERE/'gen12.cpp'), '-o', str(exe)]
        subprocess.run(build, check=True)
        if generate(exe, 11, 30, 5) != (old, 81) or len(old) != 26:
            raise AssertionError('Eleven-point generator cross-check failed')
        arrays, count = generate(exe, 12, 34, 5)
        if count != 4353 or len(arrays) != 559:
            raise AssertionError('Twelve-point generation audit failed')
        if args.ascending:
            subprocess.run(build + ['-DASCENDING'], check=True)
            if generate(exe, 12, 34, 5)[0] != arrays:
                raise AssertionError('Degree-order cross-check failed')
    T = tab(8)
    histogram = Counter()
    for A in sorted(arrays):
        possible, nodes = check(A, 8, T)
        if possible:
            raise AssertionError(('Unexcluded graph', A))
        histogram[nodes] += 1
    print('Twelve-point branch nodes:', sum(k*v for k,v in histogram.items()))
    print('All 559 excluded; histogram', dict(sorted(histogram.items())))


if __name__ == '__main__':
    main()
