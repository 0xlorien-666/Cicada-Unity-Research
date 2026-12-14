#!/usr/bin/env python3
"""Reproduce fixed tag sensitivity audit from two pinned upstream files.
Usage: python tag_sensitivity.py canon_256.hex canon_256_decpref.bin
Does not fetch sources or tune parameters.
"""
from pathlib import Path
from collections import Counter
from itertools import product
import sys

a = bytes.fromhex(Path(sys.argv[1]).read_text())
b = Path(sys.argv[2]).read_bytes()
assert len(a) == len(b) == 256
dif = [i for i in range(256) if a[i] != b[i]]
assert dif == [25,175,182,199,215,237], dif
assert [a[i] for i in (45,50,246)] == [107,47,198]
def score(z):
    counts = [0,0]
    both = 0
    for i in range(0,256,64):
        for j in range(0,32,2):
            x,y = z[i+j]%29,z[i+j+32]%29
            h = (int((x+y)%29==z[i+j+1]%29),int((x+2*y)%29==z[i+j+33]%29))
            counts = [x+y for x,y in zip(counts,h)]
            both += h[0]*h[1]
    return counts,both
print('canonical',score(a),'decimal-preferred',score(b))
dist = Counter()
for mask in product((0,1),repeat=len(dif)):
    z = bytearray(a)
    for i,m in zip(dif,mask):
        if m: z[i] = b[i]
    dist[sum(score(z)[0])] += 1
print('sensitivity distribution',sorted(dist.items()))
