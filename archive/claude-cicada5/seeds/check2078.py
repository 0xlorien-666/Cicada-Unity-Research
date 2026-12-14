import sys, numpy as np
from seed_battery import score, NNULL, KL, all_sections
from gens import GENS
sys.path.insert(0,'/home/claude/cicada5'); from gp import _eng_to_idx
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import GP
import book_seeds_words as W
for w in W.words:
    s=sum(GP[i] for i in _eng_to_idx(w.replace(' ','').replace(',',''))) if any(c.isalpha() for c in w) else 0
    if s==2078: print('2078 = gematria sum of',repr(w))
rng=np.random.default_rng(29); null=rng.integers(0,29,(NNULL,KL))
cand=np.vstack([GENS['sha512_bytes_be4'](2078,KL), np.random.default_rng(99).integers(0,29,(1500,KL))])
Z=[]
for s in all_sections():
    if s['solved']: continue
    for pi,pg in enumerate(s['pages']):
        c=np.asarray(pg if pi else s['c'])
        if len(c)<40: continue
        r=score(c,cand,null); Z.append(np.max([x[0] for x in r],0))
Z=np.array(Z); m=Z.mean(0)
print('2078 per-page z:',np.round(Z[:,0],1))
print('2078 mean %.3f | 1500 fresh random streams: mean %.3f sd %.3f max %.3f ; rank of 2078: %d/1501'%(m[0],m[1:].mean(),m[1:].std(),m[1:].max(),(m>m[0]).sum()+1))
