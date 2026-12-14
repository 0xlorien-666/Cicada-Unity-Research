from pathlib import Path
import numpy as np
exec((Path(__file__).parent/'counter_family_zoom.py').read_text().split('print(\'RADIX')[0])
rng=np.random.default_rng(42183)
N=20000
# Pre-fixed phases and shifts, no scan. Uniform GP weights match original seam test.
# U40 phase previously exploratory, not confirmed. U33B positive reference only.
specs=[('U06',8,812,1145,11,80,38,28,1,12),('U54',15,0,308,9,50,11,25,0,12),('U40',14,0,3008,8,50,10,25,0,12),('U33B',13,91,1559,8,80,79,28,1,15)]
for name,s,a,b,h,period,phase,width,half,shift in specs:
 x=seq(text(s))[a:b];d=np.r_[-1,np.diff(x)%29];e=edges(len(x),h,period,phase,width,half);l,r=e.T
 ends=np.cumsum([len(seq(p['text'])) for p in D[s]['pages']]);pages=np.searchsorted(ends,np.arange(a,b),side='right');cross=pages[l]!=pages[r];
 def calc(q):
  v=(q[:,r]-q[:,l])%29
  z=LL[1,v];normal=LL[1,(v-shift)%29]
  return np.c_[z[:,cross].sum(1), (z-normal)[:,cross].sum(1), normal[:,~cross].sum(1), (normal-z)[:,~cross].sum(1)]
 o=calc(d[None])[0]; null=[]
 for j in range(N//200):
  q=np.tile(d,(200,1))
  for p in np.unique(pages):
   ids=np.flatnonzero((pages==p)&(np.arange(len(d))>=h));q[:,ids]=d[ids[(np.arange(len(ids))[None,:]+rng.integers(len(ids),size=(200,1)))%len(ids)]] if len(ids) else q[:,ids]
  null.append(calc(q))
 null=np.vstack(null);p=(1+(null>=o-1e-10).sum(0))/(N+1)
 print(name,'pairs within/cross',int((~cross).sum()),int(cross.sum()),'scores zero-cross, contrast, fixed-within, contrast',o.round(5),'p',p.round(5))
 for pp in np.unique(pages[l[cross]]):
  m=cross&(pages[l]==pp);v=(d[r[m]]-d[l[m]])%29
  print(' seam',D[s]['pages'][pp]['number'], 'pairs',m.sum(),'zero',round(LL[1,v].sum(),4),'ordinary',round(LL[1,(v-shift)%29].sum(),4))
