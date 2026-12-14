"""Harden the 'prime sentence' result.
(1) Parity-preserving null: shuffle only non-F runes (F positions fixed), so every sentence keeps its sum parity.
(2) English control: ordinary English (GPL-3, Apache-2.0, MPL-2.0 licence texts) transliterated to runes with the
    same rules, split into sentences, same test. If English also shows enrichment, it's a language effect, not design."""
import sys; sys.path.insert(0,'/home/claude/cicada5')
from lp import *; import numpy as np, sympy, re
from gp import _eng_to_idx
from transposition_test import decrypt
from prime_habit import units, PR
rng=np.random.default_rng(1033)
def ptest(v,lab,reps=4000):
    ok=np.bincount(lab)>=5; s=np.bincount(lab,weights=GP[v]).astype(int); obs=PR[s[ok]].sum()
    nf=np.where(v!=0)[0]; null=[]
    for _ in range(reps):
        w=v.copy(); w[nf]=v[rng.permutation(nf)]; t=np.bincount(lab,weights=GP[w]).astype(int); null.append(PR[t[ok]].sum())
    null=np.array(null); return int(obs),int(ok.sum()),null.mean(),(null>=obs).mean()
tot=[0,0,0.0]
for d in sections():
    if not d["pages"]: continue
    c=np.concatenate([idx(p["text"]) for p in d["pages"]]); p=decrypt(d,c)
    if p is None: continue
    o,n,m,pv=ptest(p,units(d,"sentence")); tot[0]+=o;tot[1]+=n;tot[2]+=m
    print(f"LP solved {d['_name'][:24]:24s} plain sentences prime {o:2d}/{n:<3d} null {m:5.2f} p={pv:.4f}")
print("LP solved TOTAL",tot[0],"/",tot[1],"expected %.1f"%tot[2])
for f in ("GPL-3","Apache-2.0","MPL-2.0"):
    txt=open("/usr/share/common-licenses/"+f).read()
    sents=[s for s in re.split(r"[.!?]\s",txt)]
    v=[];lab=[]
    for i,s in enumerate(sents):
        r=[x for w in re.findall(r"[A-Za-z]+",s) for x in _eng_to_idx(w)]
        v+=r; lab+=[i]*len(r)
    v=np.array(v);lab=np.array(lab)
    o,n,m,pv=ptest(v,lab,1000)
    print(f"English control {f:10s} sentences prime {o:3d}/{n:<4d} null {m:6.1f}  ratio {o/m:.2f}  p={pv:.3f}")
