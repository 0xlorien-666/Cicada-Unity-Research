import numpy as np
exec(open('/mnt/data/hollow_backward.py').read().split('# 128 hex chars')[0])
cycle=np.array([pow(27,i,29) for i in range(28)]); logs=np.full(29,-1); logs[cycle]=np.arange(28)
hashhex='36367763ab73783c7af284446c59466b4cd653239a311cb7116d4618dee09a8425893dc7500b464fdaf1672d7bef5e891c6e2274568926a49fb4f45132c2a8b4'; h=np.array([int(c,16) for c in hashhex]);
E=logs[core].reshape(8,16); G=E%7; R=E//7; T=E%4
print('reversed prefix e/g/r/t',E.ravel()[::-1][:7],G.ravel()[::-1][:7],R.ravel()[::-1][:7],T.ravel()[::-1][:7]);print('G grid\n',G[::-1,::-1]);print('R grid\n',R[::-1,::-1]);print('counts G,R,T',np.bincount(G.ravel()),np.bincount(R.ravel()),np.bincount(T.ravel()));print('G,R sums',G.sum(),R.sum());print('cycle',cycle)
# coordinate match: 1-step known transition, decompose into group shift and carry-aware state shift. Evaluate extra partial matches, excluding exact pairs from both numerator and denominator.
def spatial(z):
 e=logs[z].reshape(-1,8,16); u=e[:,:4,:]; l=e[:,4:,:]; target=(l+1)%28; d=(u-target)%28; exact=d==0; g=(d%7==0)&~exact; t=(d%4==0)&~exact
 # score partial in discovery and left regions separately, and group-state association (Pearson contingency statistic)
 return np.column_stack([exact[:,:,:8].sum((1,2)),exact[:,:,8:].sum((1,2)),g[:,:,:8].sum((1,2)),g[:,:,8:].sum((1,2)),t[:,:,:8].sum((1,2)),t[:,:,8:].sum((1,2))])
print('spatial labels exact L,R; orbit-only L,R; CRT state-only L,R',spatial(core[None])[0]);
# hash comparison: each stream matched with pre-defined reduction, reverse either alignment (equivalent two directions). Include hash low/high two-bit state projections, hash mod7 and low3bits orbit projection, index/log/GP low nibble. No fitting shifts.
labels=[];pred=[];truth=[]
for name,v,hh in [('orbit mod7',lambda z:logs[z]%7,h%7),('orbit low3',lambda z:logs[z]%7,h%8),('state high2',lambda z:logs[z]//7,h//4),('state low2',lambda z:logs[z]//7,h%4),('CRT state high2',lambda z:logs[z]%4,h//4),('CRT state low2',lambda z:logs[z]%4,h%4),('index low4',lambda z:z%16,h),('cycle low4',lambda z:logs[z]%16,h),('GP low4',lambda z:gp[z]%16,h)]:
 for rev in [False,True]: labels.append((name,rev));pred.append(v);truth.append(hh[::-1] if rev else hh)
def hashscore(z):return np.column_stack([(v(z)==hh).sum(1) for v,hh in zip(pred,truth)])
# compare max standardized score with empirical null distribution, to account for different alphabets. Use calibration controls separate from test controls.
rng=np.random.default_rng(29055); groups=[np.flatnonzero((a!=0)&(np.arange(308)<232)),np.flatnonzero((a!=0)&(np.arange(308)>=232))];N=50000
ss=[];hs=[]
for i in range(N//500):
 m=np.tile(a,(500,1))
 for g in groups:m[:,g]=rng.permuted(m[:,g],axis=1)
 zz=m[:,ids];ss.append(spatial(zz));hs.append(hashscore(zz))
ss=np.concatenate(ss);hs=np.concatenate(hs);so=spatial(core[None])[0];ho=hashscore(core[None])[0];print('spatial null mean',ss.mean(0),'hits', (ss>=so).sum(0), 'N',N)
mu=hs[:10000].mean(0);sd=hs[:10000].std(0);zs=(ho-mu)/sd;null=(hs[10000:]-mu)/sd;print('hash results',[(l,int(o),round(float(z),2),int((hs[10000:,i]>=o).sum())) for i,(l,o,z) in enumerate(zip(labels,ho,zs))]);print('hash max corrected',int((null.max(1)>=zs.max()).sum()),len(null))
# check raw orbit and rotation streams association: MI and simple lag coincidence; compare same controls anew.
def mi(z):
 e=logs[z]; o=e%7; r=e//7; counts=np.eye(28,dtype=int)[e].sum(1).reshape(-1,4,7); p=counts/128; pq=p.sum(1,keepdims=True)*p.sum(2,keepdims=True); val=np.sum(np.where(p>0,p*np.log2(np.maximum(p,1e-20)/np.maximum(pq,1e-20)),0),axis=(1,2));return val
obs=mi(core[None])[0];hits=0
for i in range(40):
 m=np.tile(a,(500,1))
 for g in groups:m[:,g]=rng.permuted(m[:,g],axis=1)
 hits+=(mi(m[:,ids])>=obs).sum()
print('orbit-state MI bits',obs,'null hits',hits,20000)
