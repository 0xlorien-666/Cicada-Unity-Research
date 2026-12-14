import numpy as np
from scipy.stats import chisquare
exec(open('/mnt/data/hollow_audit.py').read().split('gp=np.array')[0]); a=np.array([A.index(c) for c in p54+p55 if c in A]);ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel();z=a[ids][::-1];lg=np.full(29,-1);lg[[pow(27,i,29) for i in range(28)]]=np.arange(28);e=lg[z]; d=(e[64:]-e[:64])%28
print('forward residual counts',np.bincount(d,minlength=28));print('matched',np.flatnonzero(d==1));print('residual excl1',np.delete(np.bincount(d,minlength=28),1));
# inspect the remaining 51 pairs for secondary structure; shuffle lower half only, fixing the thirteen observed pairs, all upper half incl header, preserving lower residual inventory.
ix=np.flatnonzero(d!=1);i=np.arange(64);rng=np.random.default_rng(55);N=50000
# parity masks and fixed learned residual rule tested within splits by address bit 5; excludes the dominant 13 pairs to see whether a second operation generalizes.
# two-fold cross validation for constant or parity-split most frequent difference. Choose best parity and modes on training only, ties lexicographic.
P=np.array([[(int(m)&int(j)).bit_count()%2 for j in i] for m in range(1,64)])
def cv(D):
 # D batch x64. masks split by index bits 0..5, train/test swapped. choose best parity based on training only. ignore known fixed matches.
 result=np.zeros((len(D),3),int)
 for split in [16,32]:
  for val in [0,split]:
   tr=ix[(ix&split)==val];te=ix[(ix&split)!=val];
   if len(tr)==0 or len(te)==0:continue
   A=np.eye(28,dtype=np.int16)[D[:,tr]]; C=A.sum(1); m=C.argmax(1); result[:,0]+=(D[:,te]==m[:,None]).sum(1)
   # prechosen coset parity 35, 81 truncated to six address bits (35 and17); use both as a four-state grouping.
   for metric,groups in [(1,2*P[34]+P[16]),(2,P[34])]:
    for g in np.unique(groups):
     t=tr[groups[tr]==g];q=te[groups[te]==g]
     if len(t)==0 or len(q)==0:continue
     M=np.eye(28,dtype=np.int16)[D[:,t]].sum(1).argmax(1); result[:,metric]+=(D[:,q]==M[:,None]).sum(1)
 return result
obs=cv(d[None])[0];ct=np.zeros(3,int);mu=np.zeros(3,float)
for _ in range(N//500):
 q=np.tile(e[64:],(500,1));q[:,ix]=rng.permuted(q[:,ix],axis=1);D=(q-e[:64])%28;r=cv(D);ct+=(r>=obs).sum(0);mu+=r.sum(0)
print('residual holdout counts constant, four cosets, two cosets',obs,'null means',mu/N,'tail',ct,N)
