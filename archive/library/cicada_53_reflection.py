from pathlib import Path
import numpy as np,json
from collections import Counter
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
D=json.loads((R/'cicada_plane_inputs.json').read_text());raw={int(k):np.array(v['indices']) for k,v in D.items()};key=ix('ᚠᛁᚱᚠᚢᛗᚠᛖᚱᛖᚾᚠᛖ');dec={**raw,1:28-raw[1],8:(31-raw[8])%29,14:(raw[14]-key[(np.arange(len(raw[14]))+D['14']['previous_len']-2)%len(key)])%29};sel=[1,8,12,14,15]
targets=[np.concatenate([d[j] for j in sel]) for d in (raw,dec)]
def perm(p):
 t=np.arange(27)*p%53;return np.minimum(t,53-t)
def cycles(t):
 seen=set();out=[]
 for i in range(len(t)):
  if i in seen:continue
  j=i;n=0
  while j not in seen:seen.add(j);n+=1;j=t[j]
  out.append(n)
 return sorted(out)
a=np.arange(729)
def mapping(p,q):return (perm(p)[a//27]%26)*26+perm(q)[a%27]%26
def fold(m):return np.bincount(m,weights=x,minlength=676).astype(int)%29
def rank(m,n):
 parent=list(range(1352))
 def root(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 for i,j in zip(m,n+676):parent[root(i)]=root(j)
 return 1352-len({root(i) for i in range(1352)})
for p in (1,2,3,1033,3301,99,110):
 t=perm(p);print('p',p,'mod53',p%53,'axis cycles',cycles(t),'grid cycles',dict(Counter(cycles((t[:,None]*27+t).ravel()))),'fold rank',rank(mapping(1,1),mapping(p,p)),'LP1 matches',[int(sum(fold(mapping(p,p))==y)) for y in targets])
# Test every distinct sign-class multiplier on both axes, select using even positions only.
V=np.stack([fold(mapping(p,q)) for p in range(1,27) for q in range(1,27)])
for y in targets:
 hits=V==y; scores=hits[:,::2].sum(1);i=int(np.argmax(scores));print('best training (p,q)',(i//26+1,i%26+1),int(scores[i]),'test',int(hits[i,1::2].sum()),'full best',int(hits.sum(1).max()))
print('zero axes checksum',int(P[x.reshape(27,27)[0]].sum()+P[x.reshape(27,27)[1:,0]].sum()),'F count',int(sum(x.reshape(27,27)[0]==0)+sum(x.reshape(27,27)[1:,0]==0)))
print('mod53 discrete logs',pow(1033,40,53),pow(1033,14,53),3301%53)
