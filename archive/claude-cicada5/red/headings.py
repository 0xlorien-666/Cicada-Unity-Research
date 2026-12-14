"""The transcription marks red text with <...>. List every <...> block in the whole Liber Primus (LP1 + LP2),
with page, rune count and GP sum; check it matches the colour detection; test sums for primality and for
Cicada numbers, and the whole-book totals (with/without drop caps) against phi/hex relations."""
import re,sys,sympy,numpy as np,json; sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import *
blocks=[]
for d in sections():
    for p in d["pages"]:
        for m in re.finditer(r"<([^>]*)>",p["text"],re.S):
            r=idx(m.group(1)); 
            if len(r): blocks.append((d["_name"],p.get("number"),len(r),int(GP[r].sum()),lat(r)[:40]))
SPECIAL={3301,1033,1229,1031,1259,761,167,2262,4334,1440,384,409,1595277641}
for b in blocks: print(f"{b[0][:20]:20s} p{str(b[1]):>4s} n={b[2]:3d} sum={b[3]:5d} {'prime' if sympy.isprime(b[3]) else '':5s} {'<-- '+str(b[3]) if b[3] in SPECIAL else ''}  {b[4]}")
S=[b[3] for b in blocks]; N=[b[2] for b in blocks]
print("\nblocks:",len(blocks),"| primes among sums:",sum(sympy.isprime(s) for s in S),"| total runes",sum(N),"| total GP",sum(S),"phi",sympy.totient(sum(S)))
