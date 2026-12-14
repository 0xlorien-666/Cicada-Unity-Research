import numpy as np, zipfile,json
from sympy import primerange, primepi, factorint
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110)))
j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json')))); raw=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]); assert len(raw)==308
E=[0,1,12,17,28]; w=gp.copy();w[E]=0; ix=np.arange(29);ix[E]=0; ordn=np.ones(29,dtype=int);ordn[E]=0
r,c=np.indices((14,22)); d=np.minimum.reduce([r,13-r,c,21-c]).ravel(); M=np.stack([d==k for k in range(7)],axis=1).astype(int)
print('ring, raw length, remaining length, GP, index, GP prime count')
for k in range(7):
 v=raw[d==k]; print(k+1,len(v),ordn[v].sum(),w[v].sum(),ix[v].sum(),primepi(int(w[v].sum())))
print('inner rectangle 4x12',raw[d>=5].reshape(4,12)); print('inner ordinary length, GP, index',ordn[raw[d>=5]].sum(),w[raw[d>=5]].sum(),ix[raw[d>=5]].sum())
print('inner excluded global one-based positions and GP',[(int(k+1),int(raw[k]),int(gp[raw[k]])) for k in np.flatnonzero((d>=5)&(w[raw]==0))])
print('all 27 cube roots', [x for x in range(1729) if pow(x,3,1729)==1]);print('809 919 product mod1729',809*919%1729)
# Freeze ring 6, because this is an already selected feature. Shuffle all other non-F positions independently within pages.
# This preserves the two pages' exact inventories and all F positions, as well as the exact previously found ring6.
N=200000; rng=np.random.default_rng(919); groups=[np.flatnonzero((np.arange(308)<232)&(raw!=0)&(d!=5)),np.flatnonzero((np.arange(308)>=232)&(raw!=0)&(d!=5))]; other=np.arange(7)!=5
T=[809,919]; cube=[x for x in range(2,1729) if pow(x,3,1729)==1]; count=np.zeros(8,int); total=np.zeros(3,float)
for _ in range(N//1000):
 b=np.tile(raw,(1000,1))
 for ids in groups: b[:,ids]=rng.permuted(b[:,ids],axis=1)
 S=w[b]@M; L=ordn[b]@M; I=ix[b]@M
 a=np.isin(S,T); q=np.isin(S,cube)
 count += [(S[:,6]==919).sum(),a[:,6].sum(),a[:,other].any(1).sum(),q[:,6].sum(),q[:,other].any(1).sum(),((S[:,6]==919)&(L[:,6]==17)).sum(),((S[:,6]==919)&(L[:,6]==17)&(I[:,6]==253)).sum(),((S[:,6]==919)&(L[:,6]==17)&((b[:,d==6]==1).sum(1)==1)&((b[:,d==6]==12).sum(1)==1)&((b[:,d==6]==17).sum(1)==1)).sum()]
 total += [S[:,6].sum(),L[:,6].sum(),I[:,6].sum()]
print('conditional ring7 mean GP,count,index',total/N)
print('tails fixed919, fixed809or919, any remaining ring809or919, fixed any nonidentity cube root, any remaining ring any root, fixed919and17, fixed919and17and253, fixed919and17and same removed multiset',count,'N',N)
# Actual seven page55 symbols vs 4x12: same-symbol presence and complementary transforms; compare to conditional controls.
# Use only position-independent features and same page55 header fixed; ring6 stays fixed. 
header=raw[232:239]; inn=np.flatnonzero(d==6); core=np.flatnonzero(d>=5); ops=np.array([np.arange(29),-np.arange(29)%29,[0]+[pow(x,-1,29) for x in range(1,29)],[0]+[-pow(x,-1,29)%29 for x in range(1,29)],14*np.arange(29)%29,27*np.arange(29)%29]);
def stats(b):
 return np.stack([np.isin(b[:,inn],h).sum(1) for h in ops[:,header]],axis=1)
obs=stats(raw[None])[0];print('header seven indices',header,'GP',gp[header]);print('inner ring counts for header under identity, neg, inv, neginv, mult14, mult27',obs)
groups[1]=groups[1][groups[1]>=239]; sims=[]
for _ in range(100):
 b=np.tile(raw,(1000,1))
 for ids in groups:b[:,ids]=rng.permuted(b[:,ids],axis=1)
 sims.append(stats(b))
q=np.concatenate(sims); mu=q.mean(0); sd=q.std(0); print('header null means',mu,'fixed tails',(q>=obs).sum(0),'max z corrected',( ((q-mu)/sd).max(1)>=((obs-mu)/sd).max()).sum(),'N',len(q))
