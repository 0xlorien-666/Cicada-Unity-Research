#!/usr/bin/env python3
"""Reproduce R24 from pinned runes-text.txt. No retuning."""
from pathlib import Path
from collections import Counter, defaultdict
from math import log2
import sys
A="ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ"
T="F U TH O R C G W H N I J EO P X S T B E M L NG OE D A AE Y IA EA".split()
P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]
s=[[A.index(c) for c in z if c in A] for z in Path(sys.argv[1]).read_text(encoding="utf-8").split("%")]
assert len(s)==57
p=s[:50]+[[]]+s[50:]
assert len(p[16])==267 and len(p[22])==131
def lookup(page,i): return p[page][P[i]-2]
a=[lookup(16,i) for i in range(29)]
b=[lookup(22,i) for i in range(29)]
c=[b[i] for i in a]
fib=defaultdict(list)
for i,j in enumerate(c): fib[T[j]].append(T[i])
print("distinct",len(set(a)),len(set(b)),len(set(c)))
print("fibers",dict(fib))
print("conditional entropy",sum(len(v)*log2(len(v)) for v in fib.values())/29)
x=[9,7,1,2,6,12,24]
for step in range(8):
    print(step, " ".join(T[i] for i in x))
    x=[lookup(16 if step%2==0 else 22,i) for i in x]
flat=sum(p[:3],[])
assert len(flat)==729
hits=[]
for i in range(len(flat)-6):
    w=flat[i:i+7]
    if sum(w)==111 and sum(P[k] for k in w)==419:
        hits.append((i+1,i+7,w))
print("dual checksum matches",hits)
assert hits==[(377,383,[13,24,22,2,4,21,25])]
