"""Is 2078's elevation about ORDER (a real key) or just its value histogram? Score 60 shuffles of the same stream."""
import numpy as np
from seed_battery import score, NNULL, KL, all_sections
from gens import GENS
k=GENS['sha512_bytes_be4'](2078,KL); rng=np.random.default_rng(5)
cand=np.vstack([k]+[rng.permutation(k) for _ in range(60)])
print('value histogram chi2 vs uniform: %.1f (df 28)'%(((np.bincount(k,minlength=29)-KL/29)**2/(KL/29)).sum()))
null=np.random.default_rng(29).integers(0,29,(NNULL,KL)); Z=[]
for s in all_sections():
    if s['solved']: continue
    for pi,pg in enumerate(s['pages']):
        c=np.asarray(pg if pi else s['c'])
        if len(c)>=40: Z.append(np.max([x[0] for x in score(c,cand,null)],0))
m=np.array(Z).mean(0); print('original %.3f | shuffled copies mean %.3f sd %.3f max %.3f'%(m[0],m[1:].mean(),m[1:].std(),m[1:].max()))
