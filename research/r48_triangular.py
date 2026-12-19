import numpy as np,sys,hashlib,collections,itertools,math
from pathlib import Path
from numpy.lib.stride_tricks import sliding_window_view
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';b=Path(sys.argv[1]).read_bytes();assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()=='4ba23d8d01a8fefbc2c66fb8330404789214d8c2';raw=b.decode().split('%')[15:];p=[np.array([A.index(c) for c in s if c in A],int) for s in raw];assert len(p)==58 and sum(map(len,p[:56]))==12956
G=np.array([2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109]);W=np.arange(29)*(np.arange(29)-1)//2
X=[];L=[];Y=[];M=[]
for i,pg in enumerate(p[:56]):
 if len(pg)>=7:
  X.extend(sliding_window_view(pg,7));L.extend((i,j+1) for j in range(len(pg)-6))
 if len(pg)>=21:
  Y.extend(sliding_window_view(pg,21));M.extend((i,j+1) for j in range(len(pg)-20))
X=np.array(X);Y=np.array(Y);L=np.array(L);M=np.array(M);n=len(X); assert n==12626
# Same W for all windows. Each 21-window has 3 fixed positions for 7-block.
def metric(ww):
 x=ww[X].sum(axis=1);z=ww[Y].reshape(-1,3,7).sum(axis=2);both=(z.sum(axis=1)==3300)[:,None]&(z==1102);return np.array([(x==1102).sum(),(z.sum(axis=1)==3300).sum(),*both.sum(axis=0)]),x,z,both
obs,x,z,both=metric(W); print('counts W7, W21, W7 at left,center,right +W21',obs,'denominators',len(X),len(Y));print('opening target',p[1][114:121].tolist(),'W grouped',[int(W[p[1][i:i+7]].sum()) for i in [107,114,121]]);print('W7 locations',L[x==1102].tolist());print('W21 plus W7 locations',[(M[i].tolist(),z[i].tolist(),j) for i,j in zip(*np.where(both))]);
# Raw page-local word parse: slash is line break, hyphen / period separators, markers omitted.
words=[];word_locs=[]
for i,s in enumerate(raw[:56]):
 idx=0;cur=[];start=1
 for c in s:
  if c in A:
   if not cur:start=idx+1
   cur.append(A.index(c));idx+=1
  elif c in '-.':
   if len(cur)==7:words.append(cur);word_locs.append((i,start))
   cur=[]
 if len(cur)==7:words.append(cur);word_locs.append((i,start))
words=np.array(words);word_locs=np.array(word_locs);print('page-local seven-words',len(words),'W7',word_locs[W[words].sum(axis=1)==1102].tolist())
rng=np.random.default_rng(1103);null=np.array([metric(W[np.r_[0,rng.permutation(np.arange(1,29))]])[0] for _ in range(4000)]);print('null means',null.mean(axis=0),'tails >=',(1+(null>=obs).sum(axis=0))/4001)
# Ordered enumeration with exact index/GP/W checks; split first3 last4. Pack distinct ranges to avoid collisions.
U=np.indices((29,)*3).reshape(3,-1).T;V=np.indices((29,)*4).reshape(4,-1).T
u=np.stack([U.sum(axis=1),G[U].sum(axis=1),W[U].sum(axis=1)],axis=1);v=np.stack([V.sum(axis=1),G[V].sum(axis=1),W[V].sum(axis=1)],axis=1);tar=np.array([111,419,1102]);
d=collections.defaultdict(list)
for k,t in enumerate(u):d[tuple(map(int,t))].append(k)
allrows=[]
for k,t in enumerate(v):
 for j in d.get(tuple(map(int,tar-t)),()):allrows.append(np.r_[U[j],V[k]])
a=np.array(allrows);print('W1102 exact index GP candidates',len(a),'multisets',len({tuple(sorted(row)) for row in a}),'distinct sets',len({tuple(sorted(row)) for row in a if len(set(row))==7}));p1=a@np.arange(7);a=a[p1==345];print('plus positional moment345',len(a),'multisets',len({tuple(sorted(row)) for row in a}));M23=np.array([[math.comb(i,k) for k in (2,3)] for i in range(7)]);a=a[((a@M23)%91==0).all(axis=1)];print('plus both 91 gate',len(a),'indices',a.tolist());
