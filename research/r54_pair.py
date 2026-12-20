import sys,json,math
from pathlib import Path
from collections import Counter
import numpy as np
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';GP=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
U=json.loads(Path(sys.argv[1]).read_text());assert U['009_branches']['sha']=='cbdf9c111c9c2ddeee536f34f9fd679607eaab8d'
# source group boundaries, physical positions
def rows(d):
 x=[];coord=[];b={0}
 for p in d['pages']:
  local=0
  for ln,l in enumerate(p['text'].splitlines(),1):
   li=0
   for c in l:
    if c in A:
     local+=1;li+=1;x.append(A.index(c));coord.append((p['number'],local,ln,li))
    elif c in '-.':b.add(len(x))
 b.add(len(x));b=np.array(sorted(b));x=np.array(x)
 lengths=np.diff(b);sums=np.diff(np.r_[0,GP[x].cumsum()][b])
 return x,coord,b,lengths,sums
R={k:rows(v['data']) for k,v in U.items()};anchors=[1033,1103,3301];sel={};global_sel={};offset=0
for k,(x,c,b,L,S) in R.items():
 hits=np.flatnonzero((S[:-1]==185)&(S[1:]==185))
 for i in hits:print('actual pair',k,'cuts',b[i:i+3].tolist(),'GP',S[i:i+2].tolist(),'index sums',[int(x[a:z].sum()) for a,z in zip(b[i:i+2],b[i+1:i+3])],'coordinates',c[b[i]],c[b[i+2]-1],'glyphs',''.join(A[j] for j in x[b[i]:b[i+1]]),''.join(A[j] for j in x[b[i+1]:b[i+2]]))
 for label,arr,dst in [('section',anchors,sel),('global',[a-offset for a in anchors],global_sel)]:
  q=[]
  for a in arr:
   if 0<a<len(x):
    j=np.searchsorted(b,a)
    if b[j]==a:
     i=j-1;q.append(i)
     print('fixed boundary',label,k,'offset',a,'global',a+offset,'lengths',L[i:i+2].tolist(),'GP',S[i:i+2].tolist())
    else:print('not word boundary',label,k,'offset',a,'global',a+offset)
  dst[k]=q
 offset+=len(x)
print('all groups',sum(len(v[3]) for v in R.values()),'actual target counts',{n:sum(np.sum(v[4]==n) for v in R.values()) for n in [174,185,464]})
# exact target root probability
x,c,b,L,S=R['009_branches'];j=np.where(b==1033)[0][0];M=int((L==3).sum());h=int(((L==3)&(S==185)).sum());print('root length3 groups',M,'hits',h,'fixed pair conditional probability',h*(h-1)/(M*(M-1)))
# preserve each section's GP185 hit counts within exact lengths; sample uniform subsets as random independent draws conditioned distinct
N=100000;rng=np.random.default_rng(3301);any_pair=np.zeros(N,bool);section_pair=np.zeros(N,bool);global_pair=np.zeros(N,bool);pairs_count=np.zeros(N,int)
for name,(_,_,b,L,S) in R.items():
 if (S==185).sum()<2:continue
 cols=[]
 for l in np.unique(L[S==185]):
  can=np.flatnonzero(L==l);h=int(((L==l)&(S==185)).sum())
  z=rng.integers(0,len(can),(N,h));bad=(np.diff(np.sort(z,axis=1),axis=1)==0).any(axis=1)
  while bad.any():
   z[bad]=rng.integers(0,len(can),(int(bad.sum()),h));bad=(np.diff(np.sort(z,axis=1),axis=1)==0).any(axis=1)
  cols.append(can[z])
 Z=np.sort(np.concatenate(cols,axis=1),axis=1);pair=np.diff(Z,axis=1)==1
 any_pair|=pair.any(axis=1);pairs_count+=pair.sum(axis=1)
 for i in sel[name]:section_pair|=((Z[:,:-1]==i)&pair).any(axis=1)
 for i in global_sel[name]:global_pair|=((Z[:,:-1]==i)&pair).any(axis=1)
print('100000 conditional draws any pair / section anchor / global anchor',int(any_pair.sum()),int(section_pair.sum()),int(global_pair.sum()),'mean total pairs',float(pairs_count.mean()))
