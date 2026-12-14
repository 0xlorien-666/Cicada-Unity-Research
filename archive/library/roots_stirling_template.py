import numpy as np, zipfile,json,itertools
from pathlib import Path
from collections import Counter
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109])
def pages(i):return json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==i)))['pages']
def seq(t):return np.array([A.index(c) for c in t if c in A])
P=[seq(p['text']) for p in pages(9)];R=np.concatenate(P); N=len(R); H=np.concatenate([seq(p['text']) for p in pages(15)]).reshape(14,22)
coords=[(5,c) for c in range(5,17)]+[(r,16) for r in range(6,9)]+[(8,c) for c in range(15,4,-1)]+[(r,5) for r in range(7,5,-1)]
v=np.array([H[r,c] for r,c in coords]); v=v[~np.isin(v,[0,1,12,17,28])];assert len(v)==27 and gp[v].sum()==1729 and v.sum()==464
# Canonical CRT coordinate labelling: primitive roots 3,2,2 modulo 7,13,19 (check).
qs=[7,13,19]; gs=[next(g for g in range(2,q) if len({pow(g,k,q) for k in range(q-1)})==q-1) for q in qs]; print('primitive roots',gs)
# Nonzero coordinate g^e: class e mod k and phase e//k, k=(q-1)/6. zero -> (0,0).
logs=[{pow(g,e,q):e for e in range(q-1)} for g,q in zip(gs,qs)]
def digits(u):
 return [(0,0) if u%q==0 else (1+logs[i][u%q]%k,logs[i][u%q]//k) for i,(q,k) in enumerate(zip(qs,[1,2,3]))]
def perm(d):
 p=[0]
 for i,(j,phase) in enumerate(d,1):
  if j==0:p.append(i)
  else: p.append(p[j-1]);p[j-1]=i
 return tuple(p)
D=[digits(u) for u in range(N)];keys=[(perm(d),tuple(phase for j,phase in d if j)) for d in D]; assert len(set(keys))==N
print('decorated permutation count',len(set(keys)),'permutation counts',Counter(Counter(k[0] for k in keys).values()))
# Build 48 cubes: class labels and phase parity fixed; phase//2 gives ternary coordinates.
C={}
for u,d in enumerate(D):
 if not all(j for j,p in d):continue
 key=tuple((j,p%2) for j,p in d); idx=np.ravel_multi_index(tuple(p//2 for j,p in d),(3,3,3)); C.setdefault(key,np.full(27,-1))[idx]=(u+1)%N
X=np.stack([C[k] for k in sorted(C)]); assert X.shape==(48,27) and len(np.unique(X))==1296 and (X>=0).all()
# 48 Euclidean orientations plus 27 cyclic torus translations; unique affine cube maps (1296).
I=np.arange(27).reshape(3,3,3); orders=np.unique(np.array([np.roll(np.flip(I.transpose(ax),axis=tuple(i for i in range(3) if bits>>i&1)),sh,axis=(0,1,2)).ravel() for ax in itertools.permutations(range(3)) for bits in range(8) for sh in itertools.product(range(3),repeat=3)]),axis=0)
print('distinct template maps',len(orders))
# Cube key used consistently across all 48 cubes; score identical and constant shift (IC within each cube after subtraction).
# select on 24 cubes, evaluate held-out other 24, swap. Independent page-preserving controls rerun selection.
T=v[orders]; Y=R[X]; rng=np.random.default_rng(464809)
# efficient count for template shifts via pair differences; within each cube 351 pairs. First fixed orientation then 1296 maps search.
a,b=np.triu_indices(27,1);td=(T[:,a]-T[:,b])%29
# one-hot matrix for observed differences with non-F pair mask: flatten pair, difference. matrix multiply template selection on 24 cubes.
from scipy.sparse import csr_matrix
M=csr_matrix((np.ones(td.size,dtype=np.int16),(np.repeat(np.arange(len(T)),len(a)),(np.arange(len(a))[None,:]*29+td).ravel())),shape=(len(T),len(a)*29))
def feat(y):
 diff=(y[:,a]-y[:,b])%29; valid=(y[:,a]!=0)&(y[:,b]!=0); ix=np.arange(len(a))[None,:]*29+diff
 return np.bincount(ix[valid],minlength=len(a)*29).astype(np.int16)
def stat(r):
 y=r[X]; f=[feat(y[i::2]) for i in range(2)]; s=[np.asarray(M@j).ravel() for j in f]; j0=s[0].argmax();j1=s[1].argmax();return [int(s[0][j0]),int(s[1][j0]),int(s[1][j1]),int(s[0][j1]),int(s[0][j0]+s[1][j0]),int(s[1][j1]+s[0][j1]),int(j0),int(j1)]
o=stat(R); print('train0 heldout1 train1 heldout0 totals and model IDs',o);B=2000; res=[];ids=[];off=0
for p in P:ids.append(np.flatnonzero(p!=0)+off);off+=len(p)
for _ in range(B):
 r=R.copy()
 for j in ids:r[j]=rng.permutation(r[j])
 res.append(stat(r))
res=np.array(res);print('holdout null means',res[:,[1,3]].mean(0),'tails',np.sum(res[:,[1,3]]>=np.array(o)[[1,3]],axis=0),'B',B);print('combined holdout',o[1]+o[3], 'null mean', (res[:,1]+res[:,3]).mean(),'tail',sum(res[:,1]+res[:,3]>=o[1]+o[3]))
# compare 809's fixed line to template: in the canonical cube 809 changes ternary phases by a fixed vector, independently of base.
print('809 phase shifts',digits(809));
# number of same-rune pairs on each of 13 directions for Hollow template and corresponding Roots cubes.
groups=[g for g in range(2,N) if pow(g,3,N)==1 and g<pow(g,-1,N)];
for g in groups:
 dest=(1+g*(X-1))%N; lookup={p:j for j,p in enumerate(X[0])}; desti=np.array([lookup[p] for p in dest[0]]); print('direction',g,'Hollow equal',sum(v==v[desti]),'Roots equal',sum(((R[X]==R[dest])&(R[X]!=0)).ravel()))
