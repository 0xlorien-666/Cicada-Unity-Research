from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
import numpy as np
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
cuts={0,729}; n=0
for c in ''.join(pages):
 if c in A:n+=1
 elif c in '-.':cuts.add(n)
words=list(zip(sorted(cuts),sorted(cuts)[1:])); st=np.array([i for i,j in words]);en=np.array([j for i,j in words]);lens=en-st; a,b=np.triu_indices(len(words),1);diff=lens[a]!=lens[b]
for u,v in zip(a,b):
 if diff[np.where((a==u)&(b==v))[0][0]] if False else False:pass

def collisions(y):
 c=np.r_[0,np.cumsum(y)];p=np.r_[0,np.cumsum(P[y])];g=p[en]-p[st];q=c[en]-c[st];match=(g[a]==g[b])&(q[a]==q[b]);return sum(match&diff)
# 9-block phases; compare against family of block lengths 3,9,27 (cube and ternary), all cyclic phases.
blocks=[(k,np.array([(np.arange(729).reshape(-1,k)+ph)%729 for ph in range(k)])) for k in [3,9,27]]
def stat(y):
 ret=[collisions(y)]
 for k,idx in blocks:
  ret.extend(np.std(y[idx].sum(2),axis=1));ret.extend(np.std(P[y[idx]].sum(2),axis=1))
 return np.array(ret)
obs=stat(x);rng=np.random.default_rng(676729); pp=np.r_[0,np.cumsum([len(ix(p)) for p in pages])];models={}
# Shuffle blocks within same page, fixed F patterns; preserve within-block ordering.
for k in [1,2,3,9]:
 groups=[]
 for i,j in zip(pp,pp[1:]):
  d=defaultdict(list)
  for t in range(i,j-k+1,k):
   z=np.arange(t,t+k); d[tuple(x[z]==0)].append(z)
  groups.extend(np.array(g) for g in d.values() if len(g)>1)
 models[k]=groups
N=3000
for k,groups in models.items():
 null=np.empty((N,len(obs)))
 for i in range(N):
  y=x.copy()
  for g in groups:y[g]=x[g[rng.permutation(len(g))]]
  null[i]=stat(y)
 # order: collision, 3 index 3 GP, 9 index 9 GP, 27 index 27 GP
 mu=null.mean(0); sd=null.std(0); valid=sd>1e-9; valid[0]=False; z=(mu[valid]-obs[valid])/sd[valid];zn=(mu[valid]-null[:,valid])/sd[valid]
 print('block control',k,'collision obs/mean/p',obs[0],mu[0],(1+sum(null[:,0]>=obs[0]))/(N+1),'9 phase0 index obs/mean/p',obs[7],mu[7],(1+sum(null[:,7]<=obs[7]))/(N+1),'GP obs/mean/p',obs[16],mu[16],(1+sum(null[:,16]<=obs[16]))/(N+1),'all phases/lengths family p',(1+sum(zn.max(1)>=z.max()))/(N+1))
print('nine index std by phase',obs[7:16]);print('nine GP std by phase',obs[16:25])
# list actual different-length substitutions and exact distances
for i,j in zip(a,b):
 if lens[i]==lens[j]:continue
 s,t=words[i];u,v=words[j];p,q=x[s:t],x[u:v]
 if p.sum()==q.sum() and P[p].sum()==P[q].sum():print('equivalence',s+1,t,u+1,v,'delta',u-s,'indices',p.tolist(),q.tolist(),'checksums',int(p.sum()),int(P[p].sum()))
