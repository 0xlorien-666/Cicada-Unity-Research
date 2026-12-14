import numpy as np, sympy as s, itertools
exec(open('/mnt/data/hollow_audit.py').read().split('gp=np.array')[0])
a=np.array([A.index(c) for c in p54+p55 if c in A]);gp=np.array(list(s.primerange(2,110)));ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel();z=a[ids][::-1];lg=np.full(29,-1);lg[[pow(27,i,29) for i in range(28)]]=np.arange(28);e=lg[z];I=np.arange(128);v=gp[z[:7]]
def span(v):
 S={0}
 for x in v:S|={y^int(x) for y in S}
 return S
S=span(v); masks=[m for m in range(1,128) if all((int(x)&m).bit_count()%2==0 for x in v)]; print('generators',v,'span size',len(S),'dual',masks,'64 in span',64 in S)
print('dependencies',[(tuple(np.flatnonzero([(m>>j)&1 for j in range(7)])+1),m) for m in range(1,128) if np.bitwise_xor.reduce(v[[bool(m>>j&1) for j in range(7)]])==0]);
sy=np.array([2*((int(i)&masks[0]).bit_count()%2)+((int(i)&masks[1]).bit_count()%2) for i in I]); groups=np.array([I[sy==j] for j in range(4)]);print('coset groups',groups.tolist());print('header locations',sy[:7]);print('ordinary quadrant membership',np.array([np.bincount(sy[j*32:(j+1)*32],minlength=4) for j in range(4)]));
print('coset GP sums',gp[z[groups]].sum(1),'index sums',z[groups].sum(1),'cycle sums',e[groups].sum(1));print('coset GP XOR',[np.bitwise_xor.reduce(gp[z[g]]) for g in groups]);d=(e[:64]-e[64:])%28; hits=d==27;print('matches by pair class',[(i,np.count_nonzero(sy[:64]==i),np.count_nonzero(hits&(sy[:64]==i))) for i in range(4)]);print('matches by first parity',[(i,np.count_nonzero(hits&(sy[:64]//2==i))) for i in range(2)]); print('syndrome shifts axes',sy[[1,2,4,8,16,32,64]])
# exact null rank using every 7-element subset of 28 nonzero GP primes, 1,184,040 combinations, use vectorized parity constraints by counting contained sets via ranks of nullspace? sample 100k actual random without replacement on page 55 preserving prefix rule
rng=np.random.default_rng(2029);q=a[232:];q=q[q!=0]; N=100000;cnt=np.zeros(4,int);hist={};
for _ in range(N//1000):
 m=rng.permuted(np.tile(gp[q],(1000,1)),axis=1)[:,:7]; B=m.copy();rank=np.zeros(len(m),int)
 for k in range(7):
  bit=1<<k; found=(B&bit)!=0;ok=found.any(1);idx=found.argmax(1); piv=B[np.arange(len(B)),idx].copy(); B^=np.where(found,piv[:,None],0); B[np.arange(len(B)),idx]=0;rank+=ok
 for r,n in zip(*np.unique(rank,return_counts=True)):hist[int(r)]=hist.get(int(r),0)+int(n)
print('rank null',hist,N)
# hold fixed observed 13 matches and test allocation by coset, conditional on which header pairs match (prefix is fixed). Exact hypergeometric null for remaining pairs; all 13 include one at 6.
from scipy.stats import hypergeom
fixed=hits[:7]; labels=sy[:64]//2; n=57; K=int((labels[7:]==0).sum()); draws=int(hits[7:].sum()); k=int((hits[7:]&(labels[7:]==0)).sum()); print('conditional coset allocation N K draws k',n,K,draws,k,'two sided',sum(hypergeom.pmf(j,n,K,draws) for j in range(draws+1) if hypergeom.pmf(j,n,K,draws)<=hypergeom.pmf(k,n,K,draws)+1e-12));
# Compare checksum matches to fixed prior targets (only values attainable in 32-element sum) and coset balance and concentration under fixed header inventory, no search over alternate masks.
anchors=np.array([761,1031,1033,1109,1229,1259,1637,1729,2029,2113,2203,2262,3301,3571,587]);
def stat(x):
 p=gp[x[:,groups]].sum(2); ix=x[:,groups].sum(2); ee=lg[x]; hit=((ee[:,:64]-ee[:,64:])%28)==27; k0=hit[:,labels==0].sum(1); k1=hit[:,labels==1].sum(1);return np.column_stack([np.isin(p,anchors).sum(1),np.abs(p[:,0]+p[:,1]-p[:,2]-p[:,3]),np.abs(p[:,0]+p[:,2]-p[:,1]-p[:,3]),np.abs(p[:,0]+p[:,3]-p[:,1]-p[:,2]),np.abs(k0-k1),np.ptp(p,axis=1),np.ptp(ix,axis=1)])
o=stat(z[None])[0]; ct=np.zeros(len(o),int);N=50000
for _ in range(N//500):
 m=np.tile(z,(500,1));m[:,7:]=rng.permuted(m[:,7:],axis=1);ss=stat(m);ct+=(ss>=o).sum(0)
print('coset stat names anchor hits, parity balance abs35, abs81, abs114, hit imbalance, GP spread, index spread');print('obs',o,'null upper counts',ct,N)
# independent prediction: if the seven values define directions, test all 31 displacements in span vs 96 outside, excluding 64 and pairs touching header. Compare same fixed +/-1 cycle relationship per direction.
ms=np.arange(1,128); ii=np.array([I[I<(I^m)] for m in ms]); jj=ii^ms[:,None]; valid=(ii>=7)&(jj>=7); inc=np.array([m in S for m in ms]); keep=ms!=64
def directional(x):
 ee=lg[x];d=(ee[:,ii]-ee[:,jj])%28; h=((d==1)|(d==27))&valid;return np.column_stack([h[:,inc].sum((1,2)),h[:,~inc&keep].sum((1,2))])
o=directional(z[None])[0];den=np.array([valid[inc].sum(),valid[~inc&keep].sum()]);delta=o[0]/den[0]-o[1]/den[1];ct=0
for _ in range(N//250):
 m=np.tile(z,(250,1));m[:,7:]=rng.permuted(m[:,7:],axis=1);ss=directional(m);dd=ss[:,0]/den[0]-ss[:,1]/den[1];ct+=(np.abs(dd)>=abs(delta)-1e-12).sum()
print('span directional obs',o,'den',den,'rates',o/den,'two-sided tail',ct,N)
