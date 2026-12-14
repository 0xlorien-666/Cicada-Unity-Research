from pathlib import Path
import numpy as np
from math import gcd,lcm
from itertools import product
from collections import Counter
from sympy import isprime,totient
R=Path(__file__).parent
exec((R/'cicada_dimension_bridge.py').read_text().split('for n in [676,729]:')[0])
print('page lengths',list(map(lambda t:len(ix(t)),pages)))
print('cyclic vs torus (row,col), #cycles, length, count equivalent cyclic strides')
for n in [26,27]:
 for s in [11,99,110]:
  a,b=divmod(s,n); g=gcd(n*n,s); L=lcm(n//gcd(n,a),n//gcd(n,b));print(n,s,(a,b),g,n*n//g,n*n//L,L,totient(n*n//g))
# one-to-four equivalences, exact integer dual sums
print('FOUR matches')
for k in [2,3,4]:
 matches=Counter(); ordn=0
 for v in product(range(9),repeat=k):
  if sum(v)==8 and P[list(v)].sum()==23:matches[tuple(sorted(v))]+=1;ordn+=1
 print(k,ordn,dict(matches))
# all 4->1 equivalences across alphabet via unordered multisets
from itertools import combinations_with_replacement
hits=[]
for v in combinations_with_replacement(range(29),4):
 s=sum(v)
 if s<29 and P[list(v)].sum()==P[s]:hits.append((s,v))
print('all 4->1 multisets',hits,'target count',len(set(i for i,v in hits)))
# compare distinct geometry groups: residue cycles, 3x3 local and interleaved blocks, toroidal cycles
n=27; ids=np.arange(729).reshape(n,n)
parts={}
parts['cyclic99']=np.arange(729).reshape(81,9).T
parts['local9x9']=ids.reshape(3,9,3,9).transpose(0,2,1,3).reshape(9,81)
parts['interleaved3']=ids.reshape(9,3,9,3).transpose(1,3,0,2).reshape(9,81)
def orbits(s,torus):
 a,b=divmod(s,27); pos=np.arange(729); r,c=np.divmod(pos,27); nxt=((r+a)%27)*27+(c+b)%27 if torus else (pos+s)%729
 seen=set();arr=[]
 for i in pos:
  if i in seen:continue
  z=[];j=i
  while j not in seen:seen.add(j);z.append(j);j=nxt[j]
  arr.append(z)
 return np.array(arr),nxt
for s in [99,110]:parts['torus'+str(s)]=orbits(s,True)[0]
# four possible single row+column removals at corners of fixed grid
corners=np.array([np.setdiff1d(ids.ravel(),ids[i:i+26,j:j+26].ravel()) for i,j in [(0,0),(0,1),(1,0),(1,1)]])
print('boundary corner checksums GP/index/F',[(int(P[x[a]].sum()),int(x[a].sum()),int(sum(x[a]==0))) for a in corners])
# all toroidal deletion crosses (each possible row & column)
borders=np.array([np.union1d(ids[i,:],ids[:,j]) for i,j in product(range(27),repeat=2)])
gp=P[x[borders]].sum(1); ixsum=x[borders].sum(1); print('all removal crosses GP range',gp.min(),gp.max(),'index range',ixsum.min(),ixsum.max())
for k in [1033,3301,338,419,676,729,1259,1229,1031]:print('cross target GP',k,'positions',[(int(i//27+1),int(i%27+1),int(ixsum[i])) for i in np.flatnonzero(gp==k)])
# test order using both geometries and candidate steps, plus commutator grid parallelogram
moves={}
for s in [11,99,110]:
 for t in [False,True]:moves[(s,t)]=orbits(s,t)[1]
# exact finite difference parallelogram of commuting moves; 110-99=11 only on cyclic model
# torus99+torus11 differs from torus110 when 18+11 crosses a column (carry)
print('commutation step equality',[(t,int(sum(moves[(99,t)][moves[(11,t)]]==moves[(110,t)]))) for t in [False,True]])
# conditional controls, three per-move predicates + parallelogram zero
pl=np.array([isprime(i) for i in range(81*109+1)])
keys=list(parts); mk=list(moves)
def stats(y):
 v=[]
 for a in parts.values():
  gp=P[y[a]].sum(1); ix=y[a].sum(1); v.extend([sum(pl[gp]),np.std(gp),np.std(ix)])
 for a in moves.values():v.extend([sum(y==y[a]),sum(y[a]==14*y%29),sum(y[a]==27*y%29)])
 for t in [False,True]:
  a,b=moves[(99,t)],moves[(110,t)];v.append(sum((y[a[b]]-y[a]-y[b]+y)%29==0))
 return np.array(v)
obs=stats(x); rng=np.random.default_rng(9926110); ranges=[];start=0
for p in pages:
 end=start+len(ix(p));a=np.arange(start,end);ranges.append(a[x[a]!=0]);start=end
N=10000;null=np.empty((N,len(obs)))
for k in range(N):
 y=x.copy()
 for a in ranges:y[a]=rng.permutation(y[a])
 null[k]=stats(y)
mu=null.mean(0);sd=null.std(0);z=(obs-mu)/np.maximum(sd,1e-9); zn=(null-mu)/np.maximum(sd,1e-9);p=(1+(null>=obs).sum(0))/(N+1)
labels=[(k,a) for k in keys for a in ['primecount','GP SD','index SD']]+[(k,a) for k in mk for a in ['equal','times14','times27']]+[('parallelogram',t) for t in [False,True]]
for i,k in enumerate(labels):print(k,'obs',round(obs[i],4),'mean',round(mu[i],4),'p',round(p[i],5),'z',round(z[i],3))
print('family max z',z.max(),'p',(1+sum(zn.max(1)>=z.max()))/(N+1))
# Fixed held-out seven rune words; linear local predictor from 99 and 110 neighbors.
# independently hide ALL seven-rune words, prevent target runes from serving as inputs.
words=[(i,j) for i,j in zip(sorted(cuts),sorted(cuts)[1:]) if j-i==7]; hold=np.concatenate([np.arange(i,j) for i,j in words]); hidden=np.isin(np.arange(729),hold)
# Train on remaining addresses, feature neighbors selected by cyclic/torus models, affine pair relation y=a*x+b
for t in [False,True]:
 print('heldout model torus',t)
 for s in [11,99,110]:
  a=moves[(s,t)]; train=~hidden & ~hidden[a];test=hidden & ~hidden[a]; cand=[]
  for m in range(29):
   for b in range(29):cand.append((sum(x[train]==(m*x[a[train]]+b)%29),m,b))
  score,m,b=max(cand);pred=(m*x[a[test]]+b)%29; print(s,'train',score,sum(train),'test',sum(x[test]==pred),sum(test),'baseline mode',sum(x[test]==Counter(x[train]).most_common(1)[0][0]),'params',m,b)
