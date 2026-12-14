from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('H=seq(text(15))')[0])
from itertools import product
from collections import Counter
I=np.arange(29); r=gp%29; q=gp//29; h=np.array([int(totient(int(i+1))) for i in I]); inv=np.array([0]+[pow(int(i),-1,29) for i in I[1:]])
print('pair cardinalities',[(name,len(set(zip(r,s)))) for name,s in [('prime totient',(gp-1)%29),('index totient',h),('quotient',q),('reflected',r[28-I]),('inverse',r[inv])]])
for shift in [0,7,22]:
 pairs=list(zip(r,r[(I+shift)%29]));print('shift',shift,'collisions',[(i,j,pairs[i]) for i in I for j in I if j>i and pairs[i]==pairs[j]])
# Repair by ranking the colliding indices by the complementary coordinate. Preserve one original residue per group; assign missing residues in ascending or descending order to remaining indices sorted by second coordinate, tie-break by index. No fitted assignments.
missing=sorted(set(I)-set(r)); maps={};
for name,s in [('index totient',h),('quotient',q),('reflected',r[28-I]),('inverse',r[inv])]:
 for keep_hi,extra_hi,miss_hi in product([False,True],repeat=3):
  m=r.copy(); extras=[]
  for v in sorted(set(r)):
   ids=sorted(np.flatnonzero(r==v),key=lambda i:(s[i],i),reverse=keep_hi);extras+=ids[1:]
  extras=sorted(extras,key=lambda i:(s[i],i),reverse=extra_hi)
  for i,v in zip(extras,missing[::-1] if miss_hi else missing):m[i]=v
  assert len(set(m))==29
  maps.setdefault(tuple(m),(name,keep_hi,extra_hi,miss_hi))
# Also use lexicographic ranks of both channels, a fully reversible combination not preserving original residues.
for name,s in [('index totient',h),('quotient',q),('reflected',r[28-I]),('inverse',r[inv])]:
 for first,second in [(r,s),(s,r)]:
  m=np.empty(29,int);m[np.lexsort((second,first))]=I; maps.setdefault(tuple(m),('rank',name,first is r))
M=np.array(list(maps)); names=list(maps.values());print('unique fixed maps',len(M))
# Both orientations of mapping (permutation and inverse), before or after prime totients. Also compare plain prime totients and plain relabeling.
M=np.r_[M,np.argsort(M,axis=1)]; names += [('inverse map',n) for n in names.copy()]; M,ix=np.unique(M,axis=0,return_index=True);names=[names[j] for j in ix];print('incl inverse',len(M))
X=[seq(p['text']) for p in D[15]['pages']]; offsets=[0,55,84,85,229,232]
def build(x):
 n=len(x); mods=[]; lab=[]
 for off,rev,skip in product(offsets,[False,True],[False,True]):
  idx=np.arange(n)[::-1] if rev else np.arange(n); active=idx[x[idx]!=0] if skip else idx;t=np.zeros(n,int);t[active]=P[off:off+len(active)]-1;t=t[:,None];
  for sign in [-1,1]:
   for order in [0,1]:
    z=(M[:,None,:]+sign*t)%29 if order==0 else M[:,(I+sign*t)%29];z=z.copy();z[:,np.setdiff1d(np.arange(n),active),:]=I;mods.append(z.astype(np.int8));lab.extend([(off,rev,skip,sign,order,name) for name in names])
 return np.concatenate(mods),lab
A,la=build(X[0]);B,lb=build(X[1]);assert la==lb
s54=score(A[:,np.arange(len(X[0])),X[0]]);s55=score(B[:,np.arange(len(X[1])),X[1]]); print('models',len(A),'raw',*[float(score(x)) for x in X]);
for tag,s,t in [('train54',s54,s55),('train55',s55,s54)]:
 j=s.argmax();print(tag,la[j],float(s[j]),'heldout',float(t[j]));print('top10 holdout mean',float(t[np.argsort(s)[-10:]].mean()))
# Null: preserve per-page inventory and F positions. For each trial select on page54 and evaluate on page55; also max page55 controls.
rng=np.random.default_rng(2955); hits=np.zeros(3,int); N=300; obs=np.array([s54.max(),s55.max(),s55[s54.argmax()]]); null=[]
for k in range(N):
 S=[]
 for x,mat in zip(X,[A,B]):
  z=x.copy();ids=np.flatnonzero(z!=0);z[ids]=rng.permutation(z[ids]); S.append(score(mat[:,np.arange(len(z)),z]))
 v=np.array([S[0].max(),S[1].max(),S[1][S[0].argmax()]]);hits+=v>=obs;null.append(v)
print('null observed',obs.tolist(),'hits',hits.tolist(),'N',N,'means',np.mean(null,axis=0).tolist())
# Actual two-channel degeneracies for documented prime shift schedules.
for page,x in zip([54,55],X):
 for off in [0,84,85,229]:
  ids=np.flatnonzero(x!=0);t=(P[off:off+len(ids)]-1)%29; bad=np.isin(t,[0,7,22]); amb=[]
  for j,k in zip(ids,t):
   s=(r[x[j]],r[(x[j]-k)%29]); c=np.flatnonzero((r==s[0])&(r[(I-k)%29]==s[1]));
   if len(c)>1:amb.append((int(j+1),int(k),c.tolist()))
  print('ambiguity',page,off,'nonF',len(ids),'degenerate shifts',int(bad.sum()),'ambiguous observed',amb)
