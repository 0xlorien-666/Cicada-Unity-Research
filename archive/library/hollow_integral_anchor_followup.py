import numpy as np, json,zipfile
from pathlib import Path
from sympy import primerange
from itertools import product
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ';gp=np.array(list(primerange(2,110)))
j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json'))));h=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]); assert len(h)==308
E=np.array([0,1,12,17,28]); keep=~np.isin(h,E)
R=[]
for k in range(7):
 y=x=k; yy=13-k;xx=21-k
 R.append(np.array([y*22+i for i in range(x,xx+1)]+[i*22+xx for i in range(y+1,yy+1)]+[yy*22+i for i in range(xx-1,x-1,-1)]+[i*22+x for i in range(yy-1,y,-1)]))
# For observed edge averages a, x_next=2a-x. closure iff alt(a)=0 for even n; unique x0 for odd n.
def reconstruct(a,seed=None):
 a=np.asarray(a)%29;n=len(a);alt=int(a@((-1)**np.arange(n)))%29
 if n%2: seed=alt
 elif alt: return None
 elif seed is None: seed=0
 out=[seed]
 for v in a[:-1]:out.append((2*int(v)-out[-1])%29)
 out=np.array(out); assert np.array_equal((out+np.roll(out,-1))*15%29,a)
 return out
maps={'index':np.arange(29),'GP':gp%29,'GP totient':(gp-1)%29}
print('ring raw length F filtered length | raw closure residues (index GP GPtotient) | filtered closure residues')
for k,r in enumerate(R):
 f=r[keep[r]]
 def al(v):return [int(m[h[v]]@((-1)**np.arange(len(v))))%29 for m in maps.values()]
 print(k+1,len(r),sum(h[r]==0),len(f),al(r),al(f))
 for name,m in maps.items():
  a=m[h[f]]; out=reconstruct(a)
  if out is not None and len(f)%2:
   print(' unique filtered reconstruction',name,'seed',out[0],'sum index',sum(out),'F',sum(out==0),'runes',' '.join(map(str,out)))
# test if F can anchor multiple vertices while observed values are averages (on same full ring).
for k,r in enumerate(R[:3]):
 f=np.flatnonzero(h[r]==0);print('F anchor consistency ring',k+1)
 for name,m in maps.items():
  for a,b in zip(f,np.roll(f,-1)):
   if a==b:continue
   ix=np.arange(a,b if b>a else b+len(r))%len(r); v=0
   for t in m[h[r[ix]]]:v=(2*int(t)-v)%29
   print(name,int(a),int(b),v)
# conditional null: preserve page inventory, F positions; parity of surviving count. Also hold ring6/7 to avoid rediscovering prior selected checksums.
rng=np.random.default_rng(1422);B=100000;depth=np.empty(308,int)
for k,r in enumerate(R):depth[r]=k
M=np.eye(7,dtype=int)[depth];target=np.array([0,0,0,1,1,1,1]);
for fixed in [False,True]:
 groups=[np.flatnonzero((h!=0)&(np.arange(308)<232)&((depth<5) if fixed else True)),np.flatnonzero((h!=0)&(np.arange(308)>=232)&((depth<5) if fixed else True))];nexact=nrun=0
 for _ in range(B//1000):
  v=np.tile(h,(1000,1))
  for g in groups:v[:,g]=rng.permuted(v[:,g],axis=1)
  parity=((~np.isin(v,E)).astype(int)@M)%2
  nexact+=np.all(parity==target,axis=1).sum()
  nrun+=np.any(np.all(parity[:,None,:]==np.array([np.arange(7)>=k for k in range(8)])[None,:,:],axis=2),axis=1).sum()
 print('parity controls fixed inner two',fixed,'exact',nexact,'any even then odd split',nrun,'N',B)
# weights from previous audit, only measured five-dot gap patterns, 5 phases and directions; raw and filtered closed rings. Check closure for all even rings under one common rule, no independent per-ring tuning.
weights={'uniform':np.ones(5,int),'area':np.array([1,28,2,4,3]),'arc':np.array([17,2,27,8,13]),'period':np.array([12,23,9,27,26])}
for filtered in [False,True]:
 rs=[r[keep[r]] if filtered else r for r in R];rs=[r for r in rs if len(r)%2==0]; results=[]
 for (nm,m),(nw,w),phase,rev in product(maps.items(),weights.items(),range(5),[False,True]):
  q=np.roll(w[::-1] if rev else w,phase);res=[]
  for r in rs:
   wi=np.array([pow(int(t),-1,29) for t in np.resize(q,len(r))]);res.append(int(m[h[r]]@ (wi*(-1)**np.arange(len(r))))%29)
  results.append((sum(x==0 for x in res),nm,nw,phase,rev,res))
 print('weighted closure filtered',filtered,'even rings',len(rs),'best',sorted(results,reverse=True)[:5])
