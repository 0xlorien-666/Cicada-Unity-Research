import numpy as np, math
from collections import Counter
from pathlib import Path
exec(open('/mnt/data/roots_stirling_template.py').read().split('# Canonical CRT')[0])
rng=np.random.default_rng(809919)
n=np.arange(N);ids=[];off=0
for p in P: ids.append(np.flatnonzero(p!=0)+off);off+=len(p)
# One representative for each inverse pair, including self-inverse multipliers; exclude fixed addresses.
G=np.array([g for g in range(2,N) if math.gcd(g,N)==1 and g<=pow(g,-1,N)])
D=(1+G[:,None]*(n-1))%N
mask=D!=n
# 809<919, so present.
k=int(np.where(G==809)[0][0]); root=np.array([pow(int(g),3,N)==1 for g in G]); six=np.array([pow(int(g),6,N)==1 for g in G]); unit=np.gcd(n-1,N)==1
# score standardized using exact page inventory nonzero probabilities at each edge (F positions fixed).
pg=np.repeat(np.arange(len(P)),[len(p) for p in P]); f=np.stack([np.bincount(p,minlength=29) for p in P]); f[:,0]=0; m=f.sum(1); probs=f/m[:,None]; E=probs@probs.T
for i in range(len(P)): E[i,i]=(f[i]*(f[i]-1)).sum()/(m[i]*(m[i]-1))
valid=mask & (R[None,:]!=0)&(R[D]!=0); ex=(E[pg[None,:],pg[D]]*valid).sum(1)
# self inverse counts twice (same edge); adjust variance approximately; exact null maximum below.
selfinv=np.array([pow(int(g),2,N)==1 for g in G]); scale=np.sqrt(ex*(1+selfinv));
def score(r):return ((r[None,:]==r[D]) & valid).sum(1)
o=score(R); z=(o-ex)/scale
print('N, inverse representatives, cube roots, sixth roots',N,len(G),root.sum(),six.sum(),flush=True)
print('top raw',[(int(G[i]),int(o[i]),round(ex[i],2),round(z[i],3)) for i in np.argsort(-o)[:12]],flush=True)
print('top standardized',[(int(G[i]),int(o[i]),round(ex[i],2),round(z[i],3)) for i in np.argsort(-z)[:12]],flush=True)
print('809 rank raw, standardized',1+sum(o>o[k]),1+sum(z>z[k]),flush=True)
# fixed affine offset for each; all multipliers benchmark.
B=1500; out=[]
for _ in range(B):
 r=R.copy()
 for j in ids:r[j]=rng.permutation(r[j])
 s=score(r); t=(s-ex)/scale;out.append([s[k],t.max(),t[root].max(),t[six].max(),t[k]])
a=np.array(out); print('null tails fixed 809, all units, cube, six',sum(a[:,0]>=o[k]),sum(a[:,1]>=z[k]),sum(a[:,2]>=z[k]),sum(a[:,3]>=z[k]),'B',B,flush=True)
# Adjacent matches, 809 vs 919, both original and transformed neighbors.
# Same edge relation is symmetric in two endpoints; count pairs of matching edges with a natural unit address difference
# and, separately, stride in both source and destination. Circular only; no fixed address.
T=D[k]; U=(1+919*(n-1))%N
# evaluate match locations compared to random subsets of the eligible edges, preserving total count (not pages).
# Conditioning on count removes the already known match excess. Additional conditional baseline preserves unordered page-pair counts.
match=(R==R[T]) & (R!=0)&(n!=T); eligible=valid[k];
# define source adjacency in either direction under map: original adjacent source OR destination implies relation +/-1 or +/-919 on source
# count source consecutive edges, and other local offsets; no wrap at page boundaries for natural adjacency.
shifts=[1,2,3,4,5,6,7,13,19,29,41,64,91,919];
def local(b):return np.array([np.sum(b & np.roll(b,-j)) for j in shifts])
obs=local(match); groups={}
for i in np.flatnonzero(eligible): groups.setdefault(tuple(sorted((pg[i],pg[T[i]]))),[]).append(i)
groups=[(np.array(v),int(match[v].sum())) for v in groups.values()];B2=20000; localnull=[]
for _ in range(B2):
 b=np.zeros(N,bool)
 for ix,c in groups:
  if c:b[rng.choice(ix,c,replace=False)]=True
 localnull.append(local(b))
localnull=np.array(localnull);mu=localnull.mean(0);sd=localnull.std(0);oz=(obs-mu)/sd;zz=(localnull-mu)/sd
print('conditional local pattern, preserving page-pair totals; shift observed mean p_upper')
for j,o1,m1,c in zip(shifts,obs,mu,(localnull>=obs).sum(0)):print(j,o1,round(m1,3),c,B2)
print('max local standardized tail',sum(zz.max(1)>=oz.max()),B2,flush=True)
# matched rune labels and page pair patterns for audit
print('matching runs',[(i,R[i:i+3].tolist(),T[i:i+3].tolist()) for i in range(N-2) if match[i:i+3].all()])
