import numpy as np
exec(open('/mnt/data/hollow_backward.py').read().split('# 128 hex chars')[0])
cycle=np.array([pow(27,i,29) for i in range(28)]); logs=np.full(29,-1);logs[cycle]=np.arange(28)
def stat(z):
 e=logs[z]; counts=np.eye(28,dtype=int)[e].sum(1).reshape(-1,4,7); p=counts/128; pq=p.sum(1,keepdims=True)*p.sum(2,keepdims=True); mi=np.sum(np.where(p>0,p*np.log2(np.maximum(p,1e-20)/np.maximum(pq,1e-20)),0),axis=(1,2));return mi,(counts>0).sum((1,2)),counts
ob,di,co=stat(core[None]);print('observed MI, distinct, counts',ob,di,co)
rng=np.random.default_rng(1729);groups=[np.flatnonzero((a!=0)&(np.arange(308)<232)),np.flatnonzero((a!=0)&(np.arange(308)>=232))];N=100000;hits=np.zeros(5,int); mivals=[]; kvals=[]; obs7=logs[core[::-1][:7]]//7; print('obs seven states',obs7)
for i in range(N//1000):
 m=np.tile(a,(1000,1))
 for g in groups:m[:,g]=rng.permuted(m[:,g],axis=1)
 z=m[:,ids]; mi,d,c=stat(z);mivals.extend(mi);kvals.extend(d); hit=mi<=ob[0]+1e-12;full=d==28; st=logs[z[:,::-1][:,:7]]//7;pat=(st[:,:4]==st[:,:1]).all(1)&(np.sort(st[:,3:],axis=1)==np.arange(4)).all(1);hits += [hit.sum(),full.sum(),(hit&full).sum(),pat.sum(),(st==obs7).all(1).sum()]
print('null hits low MI, all28, joint, prefix pattern, exact prefix states',hits,N,'median MI',np.median(mivals));print('null lower MI full alphabet',hits[2]/hits[1]);
# same partition using all possible generators; note orbit group partition identical, state assignments may change, adjust search min MI.
gens=[k for k in range(1,28) if np.gcd(k,28)==1]; invs=np.array([pow(k,-1,28) for k in gens]);
def allgen(z):
 e=logs[z]; counts=np.eye(28,dtype=int)[e].sum(1); vals=[]
 for v in invs:
  cc=counts[:,(np.arange(28)*pow(int(v),-1,28))%28].reshape(-1,4,7);p=cc/128;pq=p.sum(1,keepdims=True)*p.sum(2,keepdims=True);vals.append(np.sum(np.where(p>0,p*np.log2(np.maximum(p,1e-20)/np.maximum(pq,1e-20)),0),axis=(1,2)))
 return np.stack(vals,axis=1)
o=allgen(core[None])[0];print('generator MI',list(zip(gens,np.round(o,5))));hits=0;N=20000
for i in range(N//500):
 m=np.tile(a,(500,1))
 for g in groups:m[:,g]=rng.permuted(m[:,g],axis=1)
 hits+=(allgen(m[:,ids]).min(1)<=o.min()+1e-12).sum()
print('allgen min MI hits',hits,N)
