#!/usr/bin/env python3
"""Parallel driver for the fixed, self-contained standard-library verification.
Usage: python3 parallel.py 3 samples.jsonl extension.jsonl > verified.csv
"""
import json
import sys
import multiprocessing as mp
from verify import verify
if __name__=='__main__':
    count=int(sys.argv[1])
    assert 1<=count<=16
    cases=[]
    for filename in sys.argv[2:]:
        with open(filename) as f:cases.extend(json.loads(line) for line in f)
    if len(set(row['n'] for row in cases))!=len(cases): raise ValueError('duplicate n')
    print('n,width,factor_count,groups,groups_eliminated_2adic,surviving_starts,product_rejections,weight_rejections,branch_nodes')
    with mp.Pool(count) as pool:
        for result in pool.imap(verify,cases):
            print(*result,sep=',',flush=True)

