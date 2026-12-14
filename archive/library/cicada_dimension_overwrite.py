from pathlib import Path
from collections import Counter,deque
import numpy as np, json
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
a=np.arange(729); assert len(x)==729
# All positions are zero-based internally. Bucket maps 729 addresses into 676.
def fold(z):return (z//27%26)*26+z%27%26
maps={'scalar':a%676,'coordinate':fold(a),'prime1033':fold(1033*a%729),'prime3301':fold(3301*a%729)}
# Sum in F29. Each pair of views is a bipartite multigraph with one edge per unknown.
def project(v,m):return np.bincount(m,weights=v,minlength=676).astype(int)%29
def recover(m,n,s,t):
 u=m;v=n+676; adj=[[] for _ in range(1352)]
 for e,(i,j) in enumerate(zip(u,v)):adj[i].append(e);adj[j].append(e)
 d=np.array([len(i) for i in adj]); q=deque(np.flatnonzero(d==1)); b=np.r_[s,t].copy(); ans=np.full(729,-1)
 while q:
  i=q.popleft()
  if d[i]!=1:continue
  e=next(e for e in adj[i] if ans[e]<0); j=v[e] if i==u[e] else u[e];ans[e]=b[i];b[j]=(b[j]-ans[e])%29;d[i]-=1;d[j]-=1
  if d[j]==1:q.append(j)
 # rank of incidence matrix = active vertices - connected components over F29
 parent=list(range(1352))
 def root(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 for i,j in zip(u,v):parent[root(i)]=root(j)
 active=set(u)|set(v); rank=len(active)-len({root(i) for i in active})
 assert np.all(ans[ans>=0]==x[ans>=0]);return rank,ans
for k,m in maps.items():
 c=np.bincount(m,minlength=676); print(k,'bucket sizes',dict(sorted(Counter(c).items())), 'target bucket sizes',c[m[376:383]].tolist(), 'target retained in singleton',sum(c[m[376:383]]==1))
from itertools import combinations
for k,l in combinations(maps,2):
 m,n=maps[k],maps[l]; rank,y=recover(m,n,project(x,m),project(x,n));print('views',k,l,'rank',rank,'free',729-rank,'recovered by peeling',sum(y>=0),'target',y[376:383].tolist())
# A lossless 729->676 representation with one sum per cell and differences for extra positions.
m=maps['coordinate']; s=project(x,m); recovered=np.empty_like(x); details=[]
for k in range(676):
 ids=np.flatnonzero(m==k); dif=(x[ids[1:]]-x[ids[0]])%29;details.extend(dif.tolist()); base=(int(s[k])-int(dif.sum()))*pow(len(ids),-1,29)%29;recovered[ids]=np.r_[base,(base+dif)%29]
print('sum + difference channels',len(s),len(details),'recovered',sum(recovered==x),'word',recovered[376:383].tolist());assert np.array_equal(x,recovered)
# Comparison with the five LP1 plates, raw and decoded, no fitted transformation.
D=json.loads((R/'cicada_plane_inputs.json').read_text());raw={int(k):np.array(v['indices']) for k,v in D.items()};key=ix('ᚠᛁᚱᚠᚢᛗᚠᛖᚱᛖᚾᚠᛖ');dec={**raw,1:28-raw[1],8:(31-raw[8])%29,14:(raw[14]-key[(np.arange(len(raw[14]))+D['14']['previous_len']-2)%len(key)])%29};sel=[1,8,12,14,15]
for k,m in maps.items():
 s=project(x,m)
 print('fixed fold comparison',k,[(name,int(sum(s==np.concatenate([d[j] for j in sel])))) for name,d in [('raw',raw),('decoded',dec)]])
# Re-encode the seven ciphertext runes as a whole integer and recover from base 3 or 27.
word=x[376:383]; value=0
for i in word:value=29*value+int(i)
def digits(v,b,n):
 out=[]
 for _ in range(n):v,r=divmod(v,b);out.append(r)
 assert v==0;return out[::-1]
print('word',word.tolist(),'integer',value,'ternary',''.join(map(str,digits(value,3,22))),'base27',digits(value,27,8),'roundtrip',digits(value,29,7))
