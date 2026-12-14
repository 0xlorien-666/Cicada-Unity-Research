import numpy as np, zipfile,json, math
from pathlib import Path
from sympy import primerange, factorint, n_order
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110))); E=[0,1,12,17,28]; w=gp.copy();w[E]=0
sec={int(n.split('/')[-2][:3]):json.loads(z.read(n))['pages'] for n in z.namelist() if n.endswith('section.json')}
def seq(p):return np.array([A.index(c) for c in p['text'] if c in A],dtype=np.int16)
P=[seq(p) for p in sec[9]]; H=np.concatenate([seq(p) for p in sec[15]]); R=np.concatenate(P); N=len(R); assert (N,len(H))==(1729,308)
r,c=np.indices((14,22));d=np.minimum.reduce([r,13-r,c,21-c]).ravel(); M=np.stack([d==k for k in range(7)],axis=1).astype(int);S=w[H]@M
pi=np.cumsum(np.isin(np.arange(8000),list(primerange(2,8000)))); lengths=np.array([len(p) for p in P]+[232,76]); allpages=[len(seq(p)) for i in sorted(sec) if i>=7 for p in sec[i]] # check indexing below
print('sections and page lengths',[(i,[len(seq(p)) for p in sec[i]]) for i in sorted(sec)])
print('ring GP, primepi, residue, gcd, order, factorization')
for k,s in enumerate(S):
 a=int(s)%N;g=math.gcd(a,N); print(k+1,int(s),pi[s],a,g,int(n_order(a,N)) if g==1 else None,factorint(int(s)))
print('target page lengths (Roots and Hollow)',lengths.tolist()); print('matching prime counts',[(k+1,int(pi[s])) for k,s in enumerate(S[:5]) if pi[s] in lengths]);print('all LP2 page length hits',[(k+1,int(pi[s])) for k,s in enumerate(S[:5]) if pi[s] in allpages])
# conditional on inner two rings fixed, exact inventories per page, F fixed. No new choices of prime count transform.
rng=np.random.default_rng(1467); B=100000; groups=[np.flatnonzero((np.arange(308)<232)&(H!=0)&(d<5)),np.flatnonzero((np.arange(308)>=232)&(H!=0)&(d<5))]; counts=np.zeros(6,int); hist=np.zeros((5,6),int)
for _ in range(B//1000):
 q=np.tile(H,(1000,1))
 for ids in groups:q[:,ids]=rng.permuted(q[:,ids],axis=1)
 sums=w[q]@M; p=pi[sums[:,:5]]; a=np.isin(p,lengths); b=np.isin(p,allpages); counts += [(p[:,3]==268).sum(),(p[:,4]==232).sum(),((p[:,3]==268)&(p[:,4]==232)).sum(),(a.sum(1)>=np.isin(pi[S[:5]],lengths).sum()).sum(),(b.sum(1)>=np.isin(pi[S[:5]],allpages).sum()).sum(),((p==268).any(1)&(p==232).any(1)).sum()]
print('null fixed ring4 268, fixed ring5 232, both fixed, at least observed hits Roots/Hollow, at least observed hits all pages, any both',counts.tolist(),B)
# Score ring-derived reversible multipliers against Roots, excluding fixed points/F, origin 1 locked from previous work.
G=np.array([int(s)%N for s in S[:5] if math.gcd(int(s),N)==1]); n=np.arange(N);D=(1+G[:,None]*(n-1))%N;valid=(D!=n)&(R[None,:]!=0)&(R[D]!=0)
def score(x):return ((x[None,:]==x[D])&valid).sum(1)
o=score(R); groups=[]; k=0
for p in P:groups.append(np.flatnonzero(p!=0)+k);k+=len(p)
B=20000; out=[]
for _ in range(B):
 q=R.copy()
 for ids in groups:q[ids]=rng.permutation(q[ids])
 out.append(score(q))
a=np.array(out); mu=a.mean(0);sd=a.std(0); zz=(a-mu)/sd; oz=(o-mu)/sd
print('outer GP multiplier, observed, expected, fixed tails',[(int(g),int(x),round(m,3),int(t)) for g,x,m,t in zip(G,o,mu,(a>=o).sum(0))]);print('max standardized tail',int((zz.max(1)>=oz.max()).sum()),B)
