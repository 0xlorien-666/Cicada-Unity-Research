from pathlib import Path
from collections import defaultdict
import numpy as np
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
cuts={0,729};n=0
for c in ''.join(pages):
 if c in A:n+=1
 elif c in '-.':cuts.add(n)
w=list(zip(sorted(cuts),sorted(cuts)[1:]));st=np.array([i for i,j in w]);en=np.array([j for i,j in w]);lens=en-st; a,b=np.triu_indices(len(w),1); diff=lens[a]!=lens[b]; delta=st[b]-st[a]
# global relabelling of non-F runes preserves exact repetitions, not numerical inventories.
def stats(y):
 g=np.r_[0,np.cumsum(P[y])];q=np.r_[0,np.cumsum(y)];gs=g[en]-g[st];qs=q[en]-q[st];h=(gs[a]==gs[b])&(qs[a]==qs[b])&diff
 return np.array([sum(h),len(set(zip(gs[a[h]],qs[a[h]]))),sum(h&(delta%9==0)),sum(h&(delta%81==0))])
obs=stats(x);rng=np.random.default_rng(534540);N=2000;null=np.array([stats(np.r_[0,rng.permutation(np.arange(1,29))][x]) for _ in range(N)])
print('global non-F relabelling preserving all repeated words; not numerical inventories')
print('pair count, unique checksum classes, multiple 9 distance, multiple 81 distance')
print('obs',obs,'means',null.mean(0),'p',(1+(null>=obs).sum(0))/(N+1))
# ordinary page inventory null, unique classes instead of pairs
ranges=[];s=0
for p in pages:
 e=s+len(ix(p));a0=np.arange(s,e);ranges.append(a0[x[a0]!=0]);s=e
null2=[]
for k in range(N):
 y=x.copy()
 for a0 in ranges:y[a0]=rng.permutation(y[a0])
 null2.append(stats(y))
null2=np.array(null2);print('page inventories and F fixed obs',obs,'mean',null2.mean(0),'p',(1+(null2>=obs).sum(0))/(N+1))
print('prime and index Pearson r',np.corrcoef(np.arange(29),P)[0,1]);print('residual GP minus 4 index', (P-4*np.arange(29)).tolist());print('actual correlation word sums',np.corrcoef([x[i:j].sum() for i,j in w],[P[x[i:j]].sum() for i,j in w])[0,1])
# verify null F count difference from parity: length difference = F count difference modulo 2.
for i,j in w:
 for k,l in w:
  if k<=i or j-i==l-k:continue
  if x[i:j].sum()==x[k:l].sum() and P[x[i:j]].sum()==P[x[k:l]].sum():print('length/F',j-i,l-k,int(sum(x[i:j]==0)),int(sum(x[k:l]==0)))
