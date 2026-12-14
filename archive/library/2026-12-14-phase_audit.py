from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parents[1]
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0]); cross=x.copy(); root=[ix(t) for t in (R/'roots_frontier/roots_source.txt').read_text().split('%')]
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0]); hollow=r.copy(); core=z.ravel()[::-1].copy()
# 27 is a primitive root. 0 is excluded, and the 28 nonzero indices have unique CRT phases.
g=27; log=np.full(29,-1,dtype=int)
for k in range(28):log[pow(g,k,29)]=k
assert len(set(log[1:]))==28
print('eigenvalue logs base 27:',[(v,int(log[v])) for v in [12,17,23,24,2,14,15,27]])
print('phase map: (rune index, log mod4, log mod7)',[(i,int(log[i]%4),int(log[i]%7)) for i in range(1,29)])
rng=np.random.default_rng(33011033); N=10000
# Test phases on non-identical, nonzero transitions: compare proportion sharing one axis.
# Also test phase progression at original and F-paused clocks. Page boundaries reset.
# Each permutation preserves F positions and rune histogram within each page.
def stat(seq):
 a=log[seq]; u=a[...,:-1];v=a[...,1:]; ok=(u>=0)&(v>=0)&(u!=v); d=(v-u)%28
 same4=((d%4==0)&ok).sum(-1); same7=((d%7==0)&ok).sum(-1); denom=ok.sum(-1)
 # Scores normalized to unequal transitions, eliminating the global repeat deficit as a confound.
 return np.stack([same4, same7,denom],axis=-1)
def clock(seq,skip):
 a=log[seq]; valid=a>=0; pos=(np.cumsum(valid,axis=-1)-1) if skip else np.arange(a.shape[-1]);
 # fixed progression +/-1 on log phase, counts across pages aggregated by offset (unknown global phase)
 out=[]
 for m in (4,7,28):
  for sign in (1,-1):
   v=(a-sign*pos)%m; out.append(np.stack([((v==k)&valid).sum(-1) for k in range(m)],axis=-1))
 return out
sets={'Cross':[cross[:262],cross[262:528],cross[528:]],'Roots':root,'Hollow':[hollow[:232],hollow[232:]],'Hollow core':[core]}
for name,pages in sets.items():
 obs=np.zeros((N+1,3),dtype=int); clocks=[None]*12
 for q in pages:
  if not len(q):continue
  q=np.asarray(q); S=np.tile(q,(N+1,1)); ids=np.flatnonzero(q!=0);S[1:,ids]=rng.permuted(S[1:,ids],axis=1)
  obs+=stat(S)
  for i,c in enumerate(clock(S,False)+clock(S,True)):
   clocks[i]=c if clocks[i] is None else clocks[i]+c
 rate=obs[:,:2]/obs[:,2,None]; mean=rate[1:].mean(0); sd=rate[1:].std(0); zscore=(rate-mean)/sd
 print('\n',name,'unequal nonzero transitions',obs[0,2],'same phase4/7 counts',obs[0,:2].tolist(),'rates',rate[0].round(4).tolist(),'null',mean.round(4).tolist(),'z',zscore[0].round(3).tolist(),'joint p',(1+sum(abs(zscore[1:]).max(1)>=abs(zscore[0]).max()))/(N+1))
 # unknown offset: max within each phase dimension and both directions; correction across 12 variants by max standardized score
 M=np.array([c.max(-1) for c in clocks]).T; Z=(M-M[1:].mean(0))/np.maximum(M[1:].std(0),1e-9); j=Z[0].argmax();print('clock best',('F-paused' if j>=6 else 'ordinary'),(4,7,28)[j%6//2],('+' if j%2==0 else '-'),'hits',M[0,j],'null mean',round(M[1:,j].mean(),3),'max standardized familywise p',(1+sum(Z[1:].max(1)>=Z[0,j]))/(N+1));print('all clocks observed',M[0].tolist(),'expected maxima',M[1:].mean(0).round(2).tolist())
# Exact relation for the prior 13 matches: -2 is one step in these coordinates.
print('27^7, 27^4:',pow(27,7,29),pow(27,4,29))
