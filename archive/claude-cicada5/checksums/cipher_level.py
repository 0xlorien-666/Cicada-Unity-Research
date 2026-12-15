"""Ciphertext-level checksums? The drop caps suggest Cicada designed numbers in the SCRAMBLED text. Test LP2 units -
pages, lines, sentences, paragraph blocks (& / § / % delimited), sections - for prime GP sums, and for sums divisible
by 29, against a parity-preserving null (non-F runes shuffled across LP2, F positions and unit lengths fixed)."""
import sys,re,numpy as np,sympy
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import *
PR=np.zeros(300000,bool); PR[list(sympy.primerange(2,300000))]=True
P=lp2_pages(); rows=[]   # (rune, page, line, sentence, block)
sent=blk=0
for n in range(56):
    for li,line in enumerate(P[n]["text"].split("\n")):
        for ch in line:
            if ch in A: rows.append((A.index(ch),n,(n,li),sent,blk))
            elif ch=='.': sent+=1
            elif ch in '&§%$': blk+=1
    blk+=1
c=np.array([r[0] for r in rows])
def labels(k):
    keys={};out=[]
    for r in rows:
        v=r[k]; out.append(keys.setdefault(v,len(keys)))
    return np.array(out)
secs=[]; 
for d in sections():
    if any(t["type"]=="UnsolvedTransformer" for t in d.get("transformers",[])): secs+= [d["_name"]]*sum(len(idx(p["text"])) for p in d["pages"])
U={"page":labels(1),"line":labels(2),"sentence":labels(3),"block":labels(4),"section":np.unique(secs,return_inverse=True)[1]}
rng=np.random.default_rng(29); nf=np.where(c!=0)[0]
for name,lab in U.items():
    ok=np.bincount(lab)>=5
    def stat(v):
        s=np.bincount(lab,weights=GP[v]).astype(int)[ok]; return PR[s].sum(), (s%29==0).sum()
    o=stat(c); null=[]
    for _ in range(1000):
        w=c.copy(); w[nf]=c[rng.permutation(nf)]; null.append(stat(w))
    null=np.array(null)
    print(f"{name:9s} units {ok.sum():4d} | prime sums {o[0]:4d} (null {null[:,0].mean():6.1f}, p={((null[:,0]>=o[0]).mean()):.3f}) | sums divisible by 29: {o[1]:3d} (null {null[:,1].mean():5.1f}, p={((null[:,1]>=o[1]).mean()):.3f})")
