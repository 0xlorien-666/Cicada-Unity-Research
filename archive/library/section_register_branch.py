from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
root=Path(__file__).parent
exec((root/'counter_family_zoom.py').read_text().split("print('RADIX")[0])
rng=np.random.default_rng(9123301); B=10000
# Fixed report alignments. Frame rows have 28 pair positions, numbered 1..28.
regs=[]
for name,s,a,b,h,sh in [('Mobius',10,0,1903,9,24),('Cuneiform',13,91,1559,8,15)]:
 x=seq(text(s))[a:b];d=np.r_[-1,np.diff(x)%29];
 if name=='Mobius':
  t=np.array([i for i in range(8,len(d),80) if i-28>=h and i+27<len(d)]); l=t[:,None]-28+np.arange(28);r=l+28
 else:
  t=np.array([i for i in range(79,len(d),80) if i-28>=h and i+27<len(d)]);l=t[:,None]-1-np.arange(28);r=t[:,None]+np.arange(28)
 v=(d[r]-d[l]-sh)%29; regs.append(v);print(name,'complete frames',len(t),'pairs',v.size)
# Four exceptional nonzero indices vs 24 ordinary, rank mapped as k+1. Null circular rotation of pair positions per frame.
labels=['Klein exceptions','first four','last four','central four']; masks=np.array([np.isin(np.arange(1,29),[1,12,17,28]),np.arange(28)<4,np.arange(28)>=24,np.isin(np.arange(28),range(12,16))]);
for prior,L in [('LP1',LL[0]),('uniform',LL[1])]:
 print('PRIOR',prior)
 for name,v in zip(['Mobius','Cuneiform'],regs):
  y=L[v]/np.log(2); C=masks.astype(float)/4-(~masks).astype(float)/24; ob=y.mean(0)@C.T; rr=(np.arange(28)[None,None,:]+rng.integers(28,size=(B,len(y),1)))%28; ny=y[np.arange(len(y))[None,:,None],rr].mean(1)@C.T; scale=ny.std(0);p=(1+np.sum((abs(ny/scale).max(1))[:,None]>=abs(ob/scale),0))/(B+1)
  print(name,'exception/edge contrasts bits per pair',list(zip(labels,ob.round(4),p.round(4))))
  print('exception halves',[(z.mean(0)@C[0]).round(4) for z in np.array_split(y,2)])
 # Fit mixture weight separately by orbit, compare with flat model on held-out frames.
 orb=np.array([next(j for j,g in enumerate([[2,27,15,14],[3,26,10,19],[4,25,22,7],[5,24,6,23],[8,21,11,18],[9,20,13,16],[1,28],[12,17]]) if k in g) for k in range(1,29)])
 def fit(z):return minimize_scalar(lambda w:-np.log1p(w*(z-1)).sum(),bounds=(0,1),method='bounded').x
 for name,v in zip(['Mobius','Cuneiform'],regs):
  q=np.exp(L[v]); gains=[]
  for train,test in [(q[:len(q)//2],q[len(q)//2:]),(q[len(q)//2:],q[:len(q)//2])]:
   base=fit(train); w=np.array([fit(train[:,orb==j]) for j in range(8)]);gain=(np.log1p(w[orb]*(test-1))-np.log1p(base*(test-1))).sum()/np.log(2); gains.append(gain)
  print(name,'orbit-specific mixture gain halves',np.round(gains,4))
# Test distinct reuse roles of gap vs active in Cuneiform and Mobius for four reported scattered links.
# Within-page endpoints only; exclude first/last 11 runes, and exclude designated primary edges.
links=[(28,24),(4,4),(20,19),(50,27)]
for name,s,a,b,h,sh in [('Mobius',10,0,1903,9,24),('Cuneiform',13,91,1559,8,15)]:
 x=seq(text(s))[a:b];d=np.r_[-1,np.diff(x)%29];page=np.repeat([p['number'] for p in D[s]['pages']],[len(seq(p['text'])) for p in D[s]['pages']])[a:b]; i=np.arange(len(d));phase=(i-(8 if name=='Mobius' else 79))%80; active=(phase<28)|(phase>=52); loc=np.zeros(len(d),bool)
 for p in np.unique(page):
  ix=np.flatnonzero(page==p);loc[ix[11:-11]]=True
 ys=[]; xs=[]; ps=[]
 for lag,shift in links:
  j=i[(i>=h+lag)&loc];j=j[page[j]==page[j-lag]]
  if name=='Mobius' and lag==28:j=j[phase[j]>=28]
  # Cuneiform mirror and scattered link occasionally coincide: omit these edges.
  if name=='Cuneiform':j=j[~((phase[j]<28)&(2*phase[j]+1==lag))]
  ys.append(LL[0][(d[j]-d[j-lag]-shift)%29]/np.log(2));xs.append(j);ps.append(page[j])
 def cscore(shifts):
  res=[]
  for y,j in zip(ys,xs):
   ph=(phase[j]+shifts)%80;m=(ph>=28)&(ph<52);res.append(y[m].mean()-y[~m].mean() if m.any() and (~m).any() else np.nan)
  return np.array(res)
 obs=cscore(0);null=np.stack([cscore(s) for s in range(80)]);good=np.isfinite(null).all(1);null=null[good];std=null.std(0);p=(abs(null/std).max(1)[:,None]>=abs(obs/std)).mean(0);print(name,"valid common shifts",len(null));print(name,'gap minus active scattered-link evidence',list(zip(links,obs.round(4),p.round(4))))
# Correcting arithmetic of 24+4: exact structure of nonzero indices under V4, no new data.
print('Caveat: phase and relation were discovered on same manuscript; within-frame rotations conditional, not fully independent. LP1 and uniform priors are sensitivity checks.')
