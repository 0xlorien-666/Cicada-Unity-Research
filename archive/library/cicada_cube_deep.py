from pathlib import Path
from itertools import product, combinations
from collections import Counter
import numpy as np
from sympy import isprime
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
cuts={0,729}; n=0
for c in ''.join(pages):
 if c in A:n+=1
 elif c in '-.':cuts.add(n)
words=list(zip(sorted(cuts),sorted(cuts)[1:])); seven=[(i,j) for i,j in words if j-i==7]
ids=np.arange(729); coords=np.array(np.unravel_index(ids,(9,9,9))).T
F=np.array([1,2,0]); G=np.array([1,3,2]); D=G-F; normal=np.cross(F,G)%9
print('cube F,G,difference,normal',F,G,D,normal)
plane=coords@normal%9
parts=np.array([ids[plane==i] for i in range(9)])
print('plane totals (GP,index,F)',[(int(P[x[a]].sum()),int(x[a].sum()),int(sum(x[a]==0))) for a in parts]);print('target coords and plane',list(zip(range(377,384),coords[376:383].tolist(),plane[376:383].tolist())))
print('word 534..540 plane',plane[533:540].tolist()); print('distinct plane count in all seven words',Counter(len(set(plane[i:j])) for i,j in seven))
# Torus line partitions, for explicitly motivated directions only.
def lines(v):
 nxt=np.ravel_multi_index(((coords+v)%9).T,(9,9,9)); seen=set(); out=[]
 for i in ids:
  if i in seen:continue
  l=[];j=i
  while j not in seen:l.append(j);seen.add(j);j=nxt[j]
  out.append(l)
 return np.array(out)
L={k:lines(v) for k,v in [('FIND',F),('FOLLOW',G),('difference',D),('x',np.array([1,0,0])),('y',np.array([0,1,0])),('z',np.array([0,0,1]))]}
for k,a in L.items():
 gp=P[x[a]].sum(1); ind=x[a].sum(1); print(k,'lines',a.shape,'GP min/max',gp.min(),gp.max(),'distinct dual sums',len(set(zip(gp,ind))))
# actual word checksum collisions; only nonidentical multisets
pairs=[(i,j) for i,j in combinations(range(len(words)),2)]
wi=np.array([x[i:j].sum() for i,j in words]); wg=np.array([P[x[i:j]].sum() for i,j in words]); wl=np.array([j-i for i,j in words]); pair=np.array(pairs)
hit=(wi[pair[:,0]]==wi[pair[:,1]])&(wg[pair[:,0]]==wg[pair[:,1]])
print('word count',len(words),'dual collision pairs',sum(hit),'different lengths',sum(hit&(wl[pair[:,0]]!=wl[pair[:,1]])))
for u,v in pair[hit]:
 i,j=words[u];k,l=words[v];print('collision',i+1,j,k+1,l,'sum',wi[u],wg[u],'lengths',j-i,l-k,'same multiset',sorted(x[i:j])==sorted(x[k:l]))
# tests fixed before control: plane checksum SDs, prime count, distinct line sums/collision pairs, line checksum GP std, index std, exact pair affine map in cube
prime=np.array([isprime(i) for i in range(81*109+1)])
starts=np.array([i for i,j in words]); ends=np.array([j for i,j in words]); difflen=wl[pair[:,0]]!=wl[pair[:,1]]
labels=['plane prime count','plane GP SD','plane index SD','plane F SD']
for k in L:labels += [k+' GP SD',k+' index SD',k+' dual collision pairs']
labels+=['word collision pairs','word different-length collision pairs']
def stats(y):
 gp=P[y[parts]].sum(1); idx=y[parts].sum(1); vals=[sum(prime[gp]),np.std(gp),np.std(idx),np.std((y[parts]==0).sum(1))]
 for a in L.values():
  g=P[y[a]].sum(1); q=y[a].sum(1); _,ct=np.unique(g*300+q,return_counts=True); vals.extend([np.std(g),np.std(q),sum(ct*(ct-1)//2)])
 g=np.r_[0,np.cumsum(P[y])]; q=np.r_[0,np.cumsum(y)]; gg=g[ends]-g[starts];qq=q[ends]-q[starts]; h=(gg[pair[:,0]]==gg[pair[:,1]])&(qq[pair[:,0]]==qq[pair[:,1]]);vals.extend([sum(h),sum(h&difflen)])
 return np.array(vals)
obs=stats(x);rng=np.random.default_rng(99110);ranges=[];start=0
for p in pages:
 end=start+len(ix(p));a=np.arange(start,end);ranges.append(a[x[a]!=0]);start=end
N=5000;null=np.empty((N,len(obs)))
for k in range(N):
 y=x.copy()
 for a in ranges:y[a]=rng.permutation(y[a])
 null[k]=stats(y)
mu=null.mean(0);sd=null.std(0);valid=sd>0; z=(obs[valid]-mu[valid])/sd[valid];zn=(null[:,valid]-mu[valid])/sd[valid]
for i,k in enumerate(labels):print(k,'obs',round(obs[i],4),'mean',round(mu[i],4),'upper p',round((1+sum(null[:,i]>=obs[i]))/(N+1),5),'lower p',round((1+sum(null[:,i]<=obs[i]))/(N+1),5))
print('family two-sided max z',abs(z).max(),'p',(1+sum(abs(zn).max(1)>=abs(z).max()))/(N+1))
# Blind hidden-word prediction using only visible lines: estimate modal index/GP sum from complete lines;
# each hidden cell may vote only when its line contains exactly one hidden rune.
hidden=np.zeros(729,bool)
for i,j in seven:hidden[i:j]=True
votes=[[] for _ in ids]; coverage=Counter()
for k,a in L.items():
 good=~hidden[a].any(1); train=a[good]; totals=list(zip(x[train].sum(1),P[x[train]].sum(1))); hist=Counter(totals)
 used=0; correct=0
 for line in a[hidden[a].sum(1)==1]:
  i=line[hidden[line]][0]; known=line[~hidden[line]]; ix0=x[known].sum(); gp0=P[x[known]].sum(); scores=np.array([hist[(ix0+r,gp0+int(P[r]))] for r in range(29)])
  if scores.max()>0 and sum(scores==scores.max())==1:
   pred=int(scores.argmax());votes[i].append(pred);used+=1;correct+=pred==x[i]
 print('blind line checksum',k,'complete training lines',len(train),'single-hidden lines',sum(hidden[a].sum(1)==1),'unique predictions',used,'correct',correct)
used=correct=0
for i in ids[hidden]:
 h=Counter(votes[i]); top=h.most_common()
 if top and (len(top)==1 or top[0][1]>top[1][1]):used+=1;correct+=top[0][0]==x[i]
print('blind vote coverage and hits',used,correct,'of',sum(hidden))
# information content of aggregate checksums, exact 7-rune counts and multiset degeneracy via DP
from functools import lru_cache
@lru_cache(None)
def count(n,s,g):
 if n==0:return int(s==g==0)
 if s<0 or s>28*n or g<2*n or g>109*n:return 0
 return sum(count(n-1,s-i,g-int(p)) for i,p in enumerate(P))
for i,j in [(376,383),(533,540)]:
 v=x[i:j];print('word exact candidate count',i+1,j,int(v.sum()),int(P[v].sum()),count(7,int(v.sum()),int(P[v].sum())))
