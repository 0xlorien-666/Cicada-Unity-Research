from pathlib import Path
import numpy as np
from math import gcd
from sympy import n_order
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
N=729; a=np.arange(N); trits=(a[:,None]//3**np.arange(5,-1,-1))%3; digits=trits.reshape(N,3,2)@np.array([3,1]); bounds=np.cumsum([0]+[len(ix(t)) for t in pages]); print('page boundaries',bounds.tolist())
primes=[int(p) for p in P]+[1033,3301]; print('prime address multipliers: order modulo 729, gcd')
for p in primes: print(p, int(n_order(p,N)) if gcd(p,N)==1 else None,gcd(p,N))
# Reversible digit rotation, versus destructive base multiplication.
rot=3*(a%243)+a//243; assert len(set(rot))==N; assert np.array_equal(a, np.argsort(rot)[rot]); print('base 3 multiplication distinct outputs',len(set(3*a%N)),'digit rotation distinct outputs',len(set(rot)))
# Candidate potentials fixed before comparison: prime-weighted exponents, p-adic strata, existing constructed 9x9 expansions.
V=[]; names=[]
def add(name,v):
 v=np.asarray(v,float); 
 if np.std(v)>0: V.append(v);names.append(name)
for t,label in [(trits,'base3'),(digits,'base9')]:
 d=t.shape[1]; weights=P[:d]
 for reverse in [False,True]:
  w=weights[::-1] if reverse else weights
  add(f'{label} weighted digits reversed={reverse}',t@w)
  add(f'{label} prime product log reversed={reverse}',t@np.log(w))
  add(f'{label} sum prime powers reversed={reverse}',(w[None,:]**t).sum(1))
 for k in range(d):add(f'{label} digit {k}',t[:,k])
for p in [2,3,5,7,11,13,17,19,23,29]:
 y=a+1;v=np.zeros(N,int)
 while np.any(y%p==0):
  m=y%p==0;v[m]+=1;y[m]//=p
 add(f'valuation {p}',v)
for name in ['1033','3301']:
 grid=np.loadtxt(R/f'cicada_{name}_9x9.csv',delimiter=',')
 for k,l in [(0,1),(0,2),(1,2)]:
  for flip in [False,True]:
   for r in range(4):
    g=np.rot90(grid.T if flip else grid,r);add(f'constructed square {name} axes {k}{l} flip {flip} rot {r}',g[digits[:,k],digits[:,l]])
V=np.array(V); W=np.array([x,P[x],P[x]-4*x]);
# Center within pages, so page composition cannot cause a spurious correlation.
def norm(Y,lo,hi):
 z=Y[...,lo:hi].astype(float).copy()
 for s,e in zip(bounds[:-1],bounds[1:]):
  s=max(s,lo)-lo;e=min(e,hi)-lo
  if e>s:z[...,s:e]-=z[...,s:e].mean(-1,keepdims=True)
 d=np.linalg.norm(z,axis=-1,keepdims=True);return z/np.where(d==0,1,d)
def cor(Y,lo,hi):return norm(V,lo,hi)@norm(Y,lo,hi).T
train=cor(W,0,bounds[2]);hold=cor(W,bounds[2],N); k,j=np.unravel_index(np.abs(train).argmax(),train.shape); direction=np.sign(train[k,j]); print('potential family',len(V)*3,'best',names[k], 'channel',j,'train',train[k,j], 'held',hold[k,j], 'signed',direction*hold[k,j]); print('all fixed correlations max',np.abs(cor(W,0,N)).max())
rng=np.random.default_rng(3301); n=2500
for block in [1,3,9]:
 vals=[]
 for _ in range(n):
  y=x.copy()
  for s,e in zip(bounds[:-1],bounds[1:]):
   if block==1:
    q=np.flatnonzero(y[s:e]!=0)+s;y[q]=rng.permutation(y[q])
   else:
    m=(e-s)//block*block;y[s:s+m]=rng.permutation(y[s:s+m].reshape(-1,block)).ravel()
  w=np.array([y,P[y],P[y]-4*y]); t=cor(w,0,bounds[2]);h=cor(w,bounds[2],N);i,jj=np.unravel_index(np.abs(t).argmax(),t.shape);vals.append([abs(t[i,jj]),np.sign(t[i,jj])*h[i,jj]])
 v=np.array(vals);print('block',block,'n',n,'train family p',(1+sum(v[:,0]>=abs(train[k,j])))/(n+1),'held signed p',(1+sum(v[:,1]>=direction*hold[k,j]))/(n+1),'held mean',v[:,1].mean())
# Prime exponent as reversible shuffle: a -> p^e*a mod729, rune value -> p^e*x mod29.
# Evaluate only pairs lying entirely within train (p0/p1) or heldout (p2); deduplicate identical maps.
params={}
for p in primes:
 if gcd(p,N*29)!=1:continue
 for e in range(1,7):
  for sign in [-1,1]:
   m=pow(p,sign*e,N);f=pow(p,sign*e,29);params.setdefault((m,f),(p,e,sign))
M=np.array(list(params)); dest=M[:,0,None]*a%N; nonself=dest!=a; trainmask=(a<bounds[2])&(dest<bounds[2])&nonself; testmask=(a>=bounds[2])&(dest>=bounds[2])&nonself
# Compare same rule on runes and positions (not independently fitted). Require at least 30 pairs each.
valid=(trainmask.sum(1)>=30)&(testmask.sum(1)>=30);M=M[valid];dest=dest[valid];trainmask=trainmask[valid];testmask=testmask[valid]
def score(y):
 hit=y[dest]==(M[:,1,None]*y%29);return (hit&trainmask).sum(1)/trainmask.sum(1),(hit&testmask).sum(1)/testmask.sum(1)
t,h=score(x);i=t.argmax();print('prime exponent linked permutations',len(M),'selected',params[tuple(M[i])],'multipliers',M[i].tolist(),'train',t[i],trainmask[i].sum(),'held',h[i],testmask[i].sum())
v=[]
for _ in range(n):
 y=x.copy()
 for s,e in zip(bounds[:-1],bounds[1:]):
  q=np.flatnonzero(y[s:e]!=0)+s;y[q]=rng.permutation(y[q])
 tt,hh=score(y);j=tt.argmax();v.append([tt[j],hh[j]])
v=np.array(v);print('linked permutation controls',n,'train p',(1+sum(v[:,0]>=t[i]))/(n+1),'held p',(1+sum(v[:,1]>=h[i]))/(n+1),'mean held',v[:,1].mean())
# synthetic positive control for potential relationship (not a cipher): sort within pages by the selected potential.
y=x.copy()
for s,e in zip(bounds[:-1],bounds[1:]): y[s+np.argsort(V[k,s:e],kind='stable')]=np.sort(x[s:e])
print('synthetic potential control index correlations',cor(np.array([y]),0,bounds[2])[k,0],cor(np.array([y]),bounds[2],N)[k,0])
from collections import Counter
for p in [1033,3301]:
 seen=set(); cycles=Counter()
 for i in range(N):
  if i in seen:continue
  j=i;n0=0
  while j not in seen:seen.add(j);n0+=1;j=p*j%N
  cycles[n0]+=1
 print('full address cycle counts',p,dict(sorted(cycles.items())))
e=next(e for e in range(243) if pow(1033,e,N)==3301%N)
print('discrete logarithm 3301 base1033 mod729',e,'check',pow(1033,e,N),'target',3301%N,'mod29 check',pow(1033,e,29),'target',3301%29)
