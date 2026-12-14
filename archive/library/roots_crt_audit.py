import numpy as np, zipfile,json,itertools
from pathlib import Path
from sympy import primerange, totient, reduced_totient
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110))); d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(t):return np.array([A.index(c) for c in t if c in A],dtype=int)
def text(s):return ''.join(p['text'] for p in d[s]['pages'])
R=seq(text(9)); N=len(R); assert N==1729
h=seq(text(15)).reshape(14,22); coords=[(5,c) for c in range(5,17)]+[(r,16) for r in range(6,9)]+[(8,c) for c in range(15,4,-1)]+[(r,5) for r in range(7,5,-1)]; v=np.array([h[r,c] for r,c in coords]); v=v[~np.isin(v,[0,1,12,17,28])]; assert (len(v),v.sum(),gp[v].sum())==(27,464,1729)
# CRT cube roots of unity: group action, not a cube root substitution on alphabet.
roots=np.array([i for i in range(N) if pow(i,3,N)==1]); mods=(7,13,19); rs=[[i for i in range(p) if pow(i,3,p)==1] for p in mods]
print('modular roots',rs,'CRT roots',roots.tolist()); print('phi lambda',totient(N),reduced_totient(N),'minus12',(-12)%N,'residues',[(-12)%p for p in mods]); print('sum roots',roots.sum(),'sum mod N',roots.sum()%N)
rootcube=np.empty((3,3,3),int)
for a in roots: rootcube[tuple(rs[j].index(int(a%p)) for j,p in enumerate(mods))]=a
print('root cube',rootcube.tolist()); pos=np.arange(N); unseen=set(pos); orbits=[]
while unseen:
 a=min(unseen); o=np.unique(a*roots%N); orbits.append(o); unseen-=set(o)
from collections import Counter
print('orbit sizes',Counter(map(len,orbits)))
# Three fixed, natural address origins. Check equality, -2/14 correspondence on each group action, all 26 nonidentity roots. fixed points excluded.
paths=[]; labs=[]; pairs=[]
for origin in [0,1,864]:
 for a in roots[1:]:
  dest=(a*(pos-origin)+origin)%N; good=dest!=pos; pairs.append((pos[good],dest[good])); labs.append((origin,int(a)))
# use padded rectangular arrays and validity masks for batch
L=max(map(lambda t:len(t[0]),pairs)); ii=np.zeros((len(pairs),L),int); jj=ii.copy(); valid=np.zeros_like(ii,bool)
for k,(i,j) in enumerate(pairs):ii[k,:len(i)]=i;jj[k,:len(i)]=j;valid[k,:len(i)]=1
# Detect exact equality and two fixed Hollow multipliers, skip F for both ends.
def stats(x):
 a=x[:,ii];b=x[:,jj]; m=valid&(a!=0)&(b!=0); return np.stack([((b==a*k%29)&m).sum(-1) for k in [1,14,27]],-1)
obs=stats(R[None])[0];rng=np.random.default_rng(1729); groups=[];off=0
for p in d[9]['pages']:
 n=len(seq(p['text'])); ids=np.flatnonzero(R[off:off+n]!=0)+off;groups.append(ids);off+=n
# 2000 simulations, page inventories/F positions fixed; max-standardization using separate calibration half.
null=[]
for _ in range(100):
 m=np.tile(R,(20,1))
 for ids in groups:m[:,ids]=rng.permuted(m[:,ids],axis=1)
 null.append(stats(m))
null=np.concatenate(null);mu=null[:1000].mean(0);sd=np.maximum(null[:1000].std(0),1e-9);zz=(obs-mu)/sd; ns=(null[1000:]-mu)/sd; k,j=np.unravel_index(zz.argmax(),zz.shape); print('group action best',labs[k],[1,14,27][j],obs[k,j],mu[k,j],zz[k,j],'max corrected',sum(ns.max((1,2))>=zz.max()),1000)
# Reorder by CRT coordinates, mixed-radix coordinates, or 12^3 nested 3x4 cube.
# Known solved sections build bigram model (no Roots data used for fitting).
primes=np.array(list(primerange(2,10000))); log=np.ones((29,29))
for s in [0,1,2,3,4,5,6,16,17]:
 x=seq(text(s))
 for tr in d[s]['transformers']:
  name=tr['type']; skip=np.ones(len(x),bool);skip[tr.get('interrupt_indices',[])]=False
  if name=='AtbashTransformer':x=28-x
  elif name=='ShiftTransformer':x=(x+tr['shift'])%29
  elif name=='VigenereTransformer':x[skip]=(x[skip]-np.resize(seq(tr['key']),skip.sum()))%29
  elif name=='TotientPrimeTransformer':x[skip]=(x[skip]-(primes[:skip.sum()]-1))%29
 np.add.at(log,(x[:-1],x[1:]),1)
log=np.log(log/log.sum(1,keepdims=True)); print('raw score',log[R[:-1],R[1:]].mean())
P=[]; tags=[]
def add(grid,tag):
 for p in itertools.permutations(range(3)):
  for f in itertools.product([1,-1],repeat=3):
   P.append(grid.transpose(p)[::f[0],::f[1],::f[2]].ravel());tags.append((tag,p,f))
crt=np.empty(mods,int);crt[tuple(pos%p for p in mods)]=pos
add(crt,'CRT'); add(pos.reshape(mods),'mixed-radix')
# coarse grid 3^3 and fine 4^3: two digit orderings, and apply canonical Klein state of each Hollow rune to two fine axes.
ops=np.array([np.arange(29),-np.arange(29)%29,[0]+[pow(i,-1,29) for i in range(1,29)],[0]+[-pow(i,-1,29)%29 for i in range(1,29)]]); states=np.full(29,-1); remain=set(range(1,29))-{1,12,17,28}
while remain:
 o=ops[:,min(remain)];states[o]=np.arange(4);remain-=set(o)
print('cube states',states[v].tolist())
# one special address (0, 864, or 1728) removed; append it at original side for scoring, exclude boundary from comparison via separate test? just score full path.
for omit in [0,864,1728]:
 idx=np.delete(pos,omit); grid=idx.reshape(12,12,12)
 for typ in ['contiguous','interleaved']:
  blocks=grid.reshape(3,4,3,4,3,4).transpose(0,2,4,1,3,5).reshape(27,4,4,4) if typ=='contiguous' else grid.reshape(4,3,4,3,4,3).transpose(1,3,5,0,2,4).reshape(27,4,4,4)
  P.append(np.r_[omit,blocks.ravel()]);tags.append((omit,typ,'no key'))
  # fixed cube ordering (no 48-way key search); state bits flip two axes, six ordered axis pairs.
  for aa,bb in itertools.permutations(range(3),2):
   out=[]
   for b,s in zip(blocks,states[v]):
    sl=[slice(None)]*3
    if s&1:sl[aa]=slice(None,None,-1)
    if s&2:sl[bb]=slice(None,None,-1)
    out.extend(b[tuple(sl)].ravel())
   P.append(np.r_[omit,out]);tags.append((omit,typ,aa,bb))
P=np.array(P);assert np.all(np.sort(P,axis=1)==pos); print('routes',len(P))
def sc(x):
 a=x[:,P[:,:-1]];b=x[:,P[:,1:]];return log[a,b].mean(-1)
o=sc(R[None])[0]; null=[]
for _ in range(50):
 m=np.tile(R,(20,1))
 for ids in groups:m[:,ids]=rng.permuted(m[:,ids],axis=1)
 null.append(sc(m).max(1))
null=np.concatenate(null);print('best route',tags[o.argmax()],o.max(),'null max >=',sum(null>=o.max()),len(null));print('best CRT/mixed/nested',[(tags[i],o[i]) for i in [o[:48].argmax(),48+o[48:96].argmax(),96+o[96:].argmax()]])
