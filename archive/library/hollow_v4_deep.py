import numpy as np, zipfile,json
from sympy import primerange, factorint
from collections import Counter
from itertools import combinations,permutations
z=zipfile.ZipFile('/mnt/data/recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110)))
j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json')))); raw=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]); g=raw.reshape(14,22); core=g[3:-3,3:-3].ravel()[::-1]; exc=np.array([0,1,12,17,28]); ops=np.array([np.arange(29),-np.arange(29)%29,[0]+[pow(i,-1,29) for i in range(1,29)],[0]+[-pow(i,-1,29)%29 for i in range(1,29)]]); orbits=[]; remaining=set(range(1,29))-set(exc)
while remaining:
 x=min(remaining); o=ops[:,x];orbits.append(o);remaining-=set(o)
cl=np.full(29,-1);st=cl.copy()
for i,o in enumerate(orbits):cl[o]=i;st[o]=np.arange(4)
print('ordinary orbits (identity,neg,inverse,negative inverse)',orbits)
for name,v in [('p54',raw[:232]),('p55',raw[232:]),('core',core),('core page55',core[:7]),('core page54',core[7:]),('full',raw)]:
 mask=np.isin(v,exc); print(name,'special count',sum(mask),'ordinary count',sum(~mask),'ordinary GP sum',gp[v[~mask]].sum(),'special GP sum',gp[v[mask]].sum(),'exception positions',np.flatnonzero(mask)+1 if len(v)<150 else '');print('orbit counts',np.bincount(cl[v[~mask]],minlength=6),'state counts',np.bincount(st[v[~mask]],minlength=4))
r,c=np.indices(g.shape); ring=np.minimum.reduce([r,13-r,c,21-c]);print('ring counts and special counts');
for k in range(7):
 v=g[ring==k];print(k+1,len(v),[sum(v==x) for x in exc],sum(np.isin(v,exc)),gp[v[~np.isin(v,exc)]].sum())
# fixed test: spatial distribution of the 44 nonzero exceptions, group-preserving and state relations among ordinary core pairs.
# core 64 displacement and original 88/215, six transformations on orbit states; tests on raw and filtered sequence separately.
def stat(v):
 out=[]
 for lag in (1,7,16,64,88,215):
  if lag>=v.shape[-1]:continue
  a,b=v[...,:-lag],v[...,lag:]; valid=(cl[a]>=0)&(cl[b]>=0); match=valid&(cl[a]==cl[b]); out.extend([match.sum(-1),*((match&((st[a]^st[b])==k)).sum(-1) for k in range(4))])
 return np.stack(out,axis=-1)
for name,v in [('raw',raw),('core',core)]:
 obs=stat(v);print(name,'orbit matching by lag (total,state XOR 0,1,2,3)',obs.reshape(-1,5))
 # Preserve page composition and positions of F, and for core keep prefix fixed.
 groups=[np.flatnonzero((np.arange(len(v))<232)&(v!=0)),np.flatnonzero((np.arange(len(v))>=232)&(v!=0))] if name=='raw' else [np.arange(7,128)]
 rng=np.random.default_rng(553); sims=[];N=20000
 for _ in range(N//250):
  m=np.tile(v,(250,1));
  for ids in groups:m[:,ids]=rng.permuted(m[:,ids],axis=1)
  sims.append(stat(m))
 q=np.concatenate(sims);mu=q.mean(0);sd=q.std(0);zs=(obs-mu)/np.maximum(sd,1e-9);ns=(q-mu)/np.maximum(sd,1e-9); print('mean',mu.reshape(-1,5).round(2),'z',zs.reshape(-1,5).round(2),'max adjusted tail',sum(ns.max(1)>=zs.max()))
# Test group and state dependence in filtered full sequence as a 6x4 table. Null is label permutation within ordinary symbols: preserves counts.
v=raw[cl[raw]>=0]; counts=np.bincount(v,minlength=29);tab=counts[np.array(orbits)]; print('full 6x4 table',tab)
def mi(t):
 p=t/t.sum(axis=(-2,-1),keepdims=True); expected=p.sum(-1,keepdims=True)*p.sum(-2,keepdims=True); return np.sum(np.where(p>0,p*np.log(np.maximum(p,1e-15)/np.maximum(expected,1e-15)),0),axis=(-2,-1))
rng=np.random.default_rng(24); arr=np.tile(tab.ravel(),(100000,1));arr=rng.permuted(arr,axis=1).reshape(-1,6,4);print('MI nats',mi(tab),'null low',sum(mi(arr)<=mi(tab)))
# Spatial exception positions: compare all seven ring counts to page-specific permutation preserving F positions.
mask=np.isin(raw,exc); obs=np.bincount(ring.ravel()[mask],minlength=7);rng=np.random.default_rng(55);N=50000; null=[]
for _ in range(N//250):
 m=np.tile(mask,(250,1));
 for s,e in [(0,232),(232,308)]:
  ids=np.flatnonzero(raw[s:e]!=0)+s;m[:,ids]=rng.permuted(m[:,ids],axis=1)
 null.append(np.stack([m[:,ring.ravel()==k].sum(1) for k in range(7)],axis=-1))
q=np.concatenate(null);mu=q.mean(0);sd=q.std(0);zs=(obs-mu)/sd;print('ring exceptions',obs,'null means',mu.round(2),'z',zs.round(2),'family two-sided tail',sum((abs((q-mu)/sd)).max(1)>=abs(zs).max()));print('core exception count',obs[3:].sum(),'null <=',sum(q[:,3:].sum(1)<=obs[3:].sum()),'>=',sum(q[:,3:].sum(1)>=obs[3:].sum()))
