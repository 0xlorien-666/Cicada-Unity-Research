"""Keys from the 2013 primes TABLE (10 per row, 464 primes 2..3301; telnet version has rows 3-20 removed).
Sequences: telnet list (284 primes), full list, read row-wise and column-wise; values p mod 29 and (p-1) mod 29.
Every starting position. Decoder: interrupt + re-roll aware (deep/viterbi2.decode2).
Units: 9 unsolved sections (first 400 runes) + page 7 (the near-F-free five-dot page)."""
import sys,time; sys.path.insert(0,'/home/claude/cicada5/explore'); sys.path.insert(0,'/home/claude/cicada5/deep'); sys.path.insert(0,'/home/claude/cicada5'); sys.path.insert(0,'/home/claude/cicada5/ledger')
from common import *
import sympy
from viterbi2 import decode2
from lp import lp2_pages
full=list(sympy.primerange(2,3302)); tel=[p for p in full if not 73<=p<=1223]
def colmajor(seq,w=10):
    rows=[seq[i:i+w] for i in range(0,len(seq),w)]; return [r[c] for c in range(w) for r in rows if c<len(r)]
SEQ={"telnet rows":tel,"telnet cols":colmajor(tel),"full rows":full,"full cols":colmajor(full),"telnet rows rev":tel[::-1],"full rows rev":full[::-1]}
L=420; fam={}
for nm,s in SEQ.items():
    for tr,f in (("p",lambda p:p),("p-1",lambda p:p-1)):
        v=np.array([f(p) for p in s])%29
        for st in range(len(v)): fam[f"{nm} {tr} start{st}"]=np.resize(np.roll(v,-st),L)
names=list(fam); K=np.array([fam[k] for k in names]); print("keys:",len(K),flush=True)
def best(c):
    c=c[:400]; out=[]
    for sign in (1,-1):
        for inv in (False,True):
            sc=decode2(c,K,sign,inv); i=int(sc.argmax()); out.append((float(sc[i]),names[i],sign,inv))
    return max(out)
t0=time.time()
print("page 7:",best(lp2_pages()[7]["runes"]),flush=True)
for s in all_sections():
    if not s["solved"]: b=best(s["c"]); print(f"{s['name'][:22]:22s} {b[0]:.3f} {b[1:]} [{time.time()-t0:.0f}s]",flush=True)
