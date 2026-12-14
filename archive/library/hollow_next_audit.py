import numpy as np
exec(open('/mnt/data/hollow_audit.py').read().split('gp=np.array')[0])
a=np.array([A.index(c) for c in p54+p55 if c in A]); ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1]; z=a[ids]; u,l=z[:64],z[64:];hit=l==27*u%29
print('reproduced',len(a),len(z),hit.sum(), 'F',np.flatnonzero(a==0)+1)
# Check all 49 translations of the same 8x16 window within 14x22, two directions. Null preserves full page rune inventories and fixed F positions.
I=np.array([np.arange(308).reshape(14,22)[r:r+8,c:c+16].ravel() for r in range(7) for c in range(7)])
def scans(q):
 v=q[:,I];x,y=v[:,:,:64],v[:,:,64:];valid=(x!=0)&(y!=0);return np.stack([((x==27*y%29)&valid).sum(2),((y==27*x%29)&valid).sum(2)],-1)
o=scans(a[None])[0];print('window max',o.max(),'locations',[(j//7,j%7,k) for j,k in zip(*np.where(o==o.max()))]);print('forward window scores',o[:,0].reshape(7,7));print('reverse window scores',o[:,1].reshape(7,7));print('center',o[24]);rng=np.random.default_rng(54321);N=50000;ct=np.zeros(3,int);g=[np.flatnonzero((a!=0)&(np.arange(308)<232)),np.flatnonzero((a!=0)&(np.arange(308)>=232))]
for _ in range(N//250):
 q=np.tile(a,(250,1))
 for ix in g:q[:,ix]=rng.permuted(q[:,ix],axis=1)
 r=scans(q);ct += [(r[:,24,0]>=o[24,0]).sum(),(r.max((1,2))>=o.max()).sum(),(r[:,:,0].max(1)>=o[:,0].max()).sum()]
print('window null counts center, global both, global forward',ct,N)
# Alignment test: preserve known 13 pairs in place, shuffle other 51 lower cells. Consider a single block of residual pairs shifted by -3..3 cells circularly within the 64 positions, only count new matches when both positions are nonmatching, and penalize loss of existing pairs if interval includes them. Max net gain over all intervals, offsets. Compare same optimization to controls.
ix=np.flatnonzero(~hit);target=27*u%29;shift=np.array([-3,-2,-1,1,2,3]);J=(np.arange(64)[None,:]+shift[:,None]);ok=(J>=0)&(J<64);J=np.clip(J,0,63)
def align(q):
 eq=(q[:,J]==target[None,None,:])&ok[None];gain=eq.astype(int)-hit[None,None,:];gain=np.where(ok[None],gain,-100);pref=np.concatenate([np.zeros((len(q),len(shift),1),int),np.cumsum(gain,2)],2);best=(pref-np.minimum.accumulate(pref,axis=2)).max((1,2));return best
b=align(l[None])[0]; print('best single interval shift net gain',b);tail=0;N2=50000
for _ in range(N2//500):
 q=np.tile(l,(500,1));q[:,ix]=rng.permuted(q[:,ix],axis=1);tail+=(align(q)>=b).sum()
print('conditional interval shift null',tail,N2)
# test 13 matching pairs versus actual printed word starts or ends, independently computed from source delimiters.
import re
words=re.findall('['+A+']+',p54.replace('\n','')+p55.replace('\n','')) # page boundary no separator issue? separately below
words=re.findall('['+A+']+',p54.replace('\n',''))+re.findall('['+A+']+',p55.replace('\n',''))
length=np.array([len(w) for w in words]);start=np.r_[0,np.cumsum(length)[:-1]];end=np.cumsum(length)-1
assert sum(length)==308
feats=np.stack([np.isin(ids[:64],start),np.isin(ids[64:],start),np.isin(ids[:64],end),np.isin(ids[64:],end)],1)
obs=feats[hit].sum(0); print('word boundary hits upper start lower start upper end lower end',obs,'available',feats.sum(0));N3=100000;tail=np.zeros(4,int)
for _ in range(N3//1000):
 q=np.argsort(rng.random((1000,64)),axis=1)[:,:13];tail+=(feats[q].sum(1)>=obs).sum(0)
print('uniform conditional 13 subset word boundary tail',tail,N3)
# Original flat offsets: compressed 64 is actually 88 original manuscript positions. Test whether repeated application predicts farther pairs. Freeze multiplier 14 in forward manuscript order.
rng=np.random.default_rng(54321)
print('original raw offsets corresponding to core pairs',np.unique(ids[:64]-ids[64:]))
shifts=[88,176,264];rates=[]
for j,k in enumerate(shifts,1):
 x,y=a[:-k],a[k:];m=(x!=0)&(y!=0);p=pow(14,j,29);h=(y==p*x%29)&m;rates.append((m.sum(),h.sum()));print('recurrence step',j,'lag',k,'mul',p,'valid',m.sum(),'hits',h.sum())
# Compare repeat tests to controls preserving original page counts, F and all matched core pairs. Fix both endpoints of those pairs, no data leakage to the independent recurrence beyond the fixed positions.
fixed=np.r_[ids[:64][hit],ids[64:][hit]]; hold=np.ones(len(a),bool);hold[fixed]=False; gg=[np.flatnonzero((a!=0)&(np.arange(308)<232)&hold),np.flatnonzero((a!=0)&(np.arange(308)>=232)&hold)]
ms=[]; ob=[]
for j,k in enumerate(shifts[1:],2):
 m=(a[:-k]!=0)&(a[k:]!=0)&(hold[:-k]|hold[k:]);p=pow(14,j,29);ms.append((k,m,p));ob.append(int(((a[k:]==p*a[:-k]%29)&m).sum()))
ct=np.zeros(2,int);mean=np.zeros(2,float);N4=50000
for _ in range(N4//500):
 q=np.tile(a,(500,1));
 for i in gg:q[:,i]=rng.permuted(q[:,i],axis=1)
 for j,(k,m,p) in enumerate(ms):
  v=((q[:,k:]==p*q[:,:-k]%29)&m).sum(1);ct[j]+=(v>=ob[j]).sum();mean[j]+=v.sum()
print('held recurrence hits',ob,'null tails',ct,'means',mean/N4,'N',N4)
# Scan lag without relying on selected core shape: count forward and reverse matches at all original lags 1..264 with at least 40 available pairs; normalize by Monte Carlo mean and std to compare lengths.
K=np.arange(1,265); valid=np.array([((a[:-k]!=0)&(a[k:]!=0)).sum() for k in K]);K=K[valid>=40]; pairs=np.array([np.arange(308-k).size for k in K]);i=np.arange(308)[None,:];j=i+K[:,None];v=j<308;j=np.minimum(j,307);m=v&(a[i]!=0)&(a[j]!=0)
def lagtest(q):
 x=q[:,i];y=q[:,j];return np.stack([((y==14*x%29)&m).sum(2),((y==27*x%29)&m).sum(2)],2)
O=lagtest(a[None])[0];ns=[];N5=10000
for _ in range(N5//100):
 q=np.tile(a,(100,1))
 for ii in g:q[:,ii]=rng.permuted(q[:,ii],axis=1)
 ns.append(lagtest(q))
ns=np.concatenate(ns);mu=ns[:2000].mean(0);sd=ns[:2000].std(0);zz=(O-mu)/np.maximum(sd,1e-8);top=np.argsort(zz.ravel())[-5:][::-1];print('raw lag top',[(int(K[r]),int([14,27][c]),int(O[r,c]),round(float(zz[r,c]),3)) for r,c in [np.unravel_index(i,zz.shape) for i in top]]);print('raw lag 88',O[87],zz[87], 'global max exceed',(((ns[2000:]-mu)/np.maximum(sd,1e-8)).max((1,2))>=zz.max()).sum(),8000)
