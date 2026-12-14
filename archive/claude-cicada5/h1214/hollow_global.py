"""Global look-elsewhere for the Hollow core result: every rectangular layout of the 308 runes (all r x c = 308, both
orientations) x every number of stripped outer rings (core >= 48 runes) x every displacement d x multiplier m.
Statistic: smallest binomial p of any cell. Null: the same full search on 2000 shuffles of Hollow."""
import sys, numpy as np
from scipy.stats import binom
sys.path.insert(0,'/home/claude/cicada5/ledger'); from lp import lp2_pages
P=lp2_pages(); h=np.concatenate([P[54]['runes'],P[55]['runes']]); n=len(h); M=np.arange(1,29)[:,None]
layouts=[]
for r in range(1,n+1):
    if n%r: continue
    c=n//r
    for k in range(0,min(r,c)//2+1):
        mask=np.array([(k<=a//c<r-k) and (k<=a%c<c-k) for a in range(n)])
        if mask.sum()>=48: layouts.append((r,c,k,mask))
print(len(layouts),'layouts (incl. k=0 = whole stream)')
def best(x):
    bp=1.0; arg=None
    for r,c,k,mask in layouts:
        for d in range(1,n):
            a=np.arange(n-d); a=a[mask[a]&mask[a+d]]
            if len(a)<20: continue
            hits=((x[a+d][None,:]-M*x[a][None,:])%29==0).sum(1)
            i=int(hits.argmax()); p=binom.sf(hits[i]-1,len(a),1/29)
            if p<bp: bp=p; arg=(r,c,k,d,i+1,int(hits[i]),len(a))
    return bp,arg
obs=best(h); print('observed best p %.2e at layout %sx%s rings %s d=%s m=%s hits %s/%s'%(obs[0],*obs[1]))
rng=np.random.default_rng(1); nul=[best(rng.permutation(h))[0] for _ in range(2000)]
print('shuffled Hollow: median best p %.2e; P(null best <= observed) = %.3f'%(np.median(nul),np.mean(np.array(nul)<=obs[0])))
