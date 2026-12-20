import json,math,hashlib
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations
import numpy as np
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
G=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
U=json.loads(Path('mobius/unsolved.json').read_text())
assert U['009_branches']['sha']=='cbdf9c111c9c2ddeee536f34f9fd679607eaab8d'
def parse(t):
 x=[];cuts={0}
 for c in t:
  if c in A:x.append(A.index(c))
  elif c in '-.':cuts.add(len(x))
 cuts.add(len(x));return np.array(x),np.array(sorted(cuts))
def sig(w):return int(G[w].sum()),int(w.sum())
R={k:parse(''.join(p['text'] for p in v['data']['pages'])) for k,v in U.items()}
x,b=R['009_branches'];assert len(x)==1729
for filename,blob,offset in [('liber_primus.txt','4ba23d8d01a8fefbc2c66fb8330404789214d8c2',15),('r55/third.txt','43bfeb6bf8dabaf25b0446cc519f8d91d205d8a7',0)]:
 data=Path(filename).read_bytes();assert hashlib.sha1(f'blob {len(data)}\0'.encode()+data).hexdigest()==blob
 pp=data.decode().split('%');y,c=parse(''.join(pp[offset+8:offset+15]))
 print('SOURCE',filename,'pages',len(pp)-offset,'n',len(y),'exact runes',np.array_equal(x,y),'boundary symdiff',len(set(b)^set(c)),'anchor cuts in source?',all(i in c for i in [1030,1033,1036,1451,1454]))
 if len(y)==len(x):print(' mismatches',np.where(x!=y)[0].tolist()[:30])
 print(' p8-14 lengths',[len(parse(q)[0]) for q in pp[offset+8:offset+15]])
assert sig(x[1030:1033])==(185,49) and sig(x[1033:1036])==(185,51) and sig(x[1451:1454])==(185,51)
for cut in [1033,197,615,1451,696]:
 print('fixed translated/mirror cut',cut,'whole pair',all(i in b for i in [cut-3,cut,cut+3]) and not any(i in b for i in [cut-2,cut-1,cut+1,cut+2]),'L',x[cut-3:cut].tolist(),sig(x[cut-3:cut]),'R',x[cut:cut+3].tolist(),sig(x[cut:cut+3]))
def words3(x,b):
 return [(int(a),sig(x[a:z])) for a,z in zip(b,b[1:]) if z-a==3]
w=words3(x,b);loc=np.array([a for a,s in w]);m=len(loc);assert m==96
pairs=np.array(list(combinations(loc,2)));print('exact conditioned same residue',[(p,int((np.diff(pairs,axis=1).ravel()%p==0).sum()),len(pairs)) for p in [7,13,19]],'exact distance418',int((np.diff(pairs,axis=1).ravel()==418).sum()))
def groups(a,b):
 w=words3(a,b); d=defaultdict(list)
 for i,s in w:d[s].append(i)
 print('repeated checksum list',[(s,t) for s,t in d.items() if len(t)>1]);return w,d
_,d=groups(x,b)
# All matching pairs, position-wise conditional shuffling using groups of equal labels.
N=20000;rng=np.random.default_rng(3301)
def controls(w,mods):
 a=np.array([v for v,s in w]);s=[s for v,s in w];d=defaultdict(list)
 for i,z in enumerate(s):d[z].append(i)
 pairs=np.array([q for v in d.values() for q in combinations(v,2)]).reshape(-1,2)
 if len(pairs)==0:return np.zeros(len(mods),int),np.zeros((N,len(mods)),int),0
 obs=(np.diff(a[pairs],axis=1)%np.array(mods)==0).sum(axis=0)
 r=np.array([rng.permutation(len(a)) for _ in range(N)]);delta=a[r[:,pairs[:,0]]]-a[r[:,pairs[:,1]]]
 null=(delta[:,:,None]%np.array(mods)==0).sum(axis=1)
 return obs,null,len(pairs)
mods=[7,13,19];obs,null,P=controls(w,mods)
print('ROOT all repeated pair count',P,'factor observations',obs,'means',null.mean(0),'tails',(1+(null>=obs).sum(0))/(N+1))
sd=null.std(0);z=(obs-null.mean(0))/sd;zz=(null-null.mean(0))/sd;print('ROOT standardized scores',z,'family tail',(1+(zz.max(1)>=z.max()).sum())/(N+1))
obs2=0;n2=np.zeros(N);pair2=0
for k,(y,c) in R.items():
 if k=='009_branches':continue
 a,t,p=controls(words3(y,c),[19]);print('holdout',k,len(y),p,a[0],t.mean());obs2+=a[0];n2+=t[:,0];pair2+=p
print('HOLDOUT pooled matching pairs',pair2,'same residue19',obs2,'expected',n2.mean(),'tail',(1+(n2>=obs2).sum())/(N+1))
M=1729;unit=1;H={1};stack=[1]
while stack:
 a=stack.pop()
 for g in [1033,3301]:
  v=a*g%M
  if v not in H:H.add(v);stack.append(v)
print('group size',len(H),'1033 and1451 in orbit1',1033 in H,1451 in H,'ratio',1451*pow(1033,-1,M)%M)
print('pure powers reaches',[(g,[i for i in range(216) if 1033*pow(g,i,M)%M==1451][:8]) for g in [1033,3301]])
for p in [7,13,19]:print('residues',p,1033%p,1451%p)
