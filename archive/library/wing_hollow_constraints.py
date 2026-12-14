import zipfile,json,itertools,math,collections
from pathlib import Path
import numpy as np,sympy as sp
z=zipfile.ZipFile(Path(__file__).with_name('cicada_tools-main.zip'))
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; ps=np.array(list(sp.primerange(2,100000)),dtype=np.int64); gp=ps[:29]
d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(t):return np.array([a.index(c) for c in t if c in a],dtype=int)
def raw(i):return np.concatenate([seq(p['text']) for p in d[i]['pages']])
def sentences(i):return [seq(t) for t in '.'.join([]).join(p['text'] for p in d[i]['pages']).split('.') if len(seq(t))]
def decode(i):
 s=raw(i).copy()
 for t in d[i]['transformers']:
  k=t['type']; ids=np.setdiff1d(np.arange(len(s)),t.get('interrupt_indices',[]))
  if k=='AtbashTransformer':s=28-s
  elif k=='ShiftTransformer':s=(s+t['shift'])%29
  elif k=='VigenereTransformer':s[ids]=(s[ids]-np.resize(seq(t['key']),len(ids)))%29
  elif k=='TotientPrimeTransformer':s[ids]=(s[ids]-(ps[:len(ids)]-1))%29
 return s
s=sentences(12); M=np.array([np.bincount(x,minlength=29) for x in s]); sums=M@gp; chosen=np.array([sp.isprime(int(v)) for v in sums]); A=M[chosen]; target=sums[chosen]; lens=A.sum(1); ix=np.array([int(sp.primepi(int(x))) for x in target]); print('prime sums',target,'indices',ix,'lengths',lens)
print('ranks seven, seven+total, all23, all23+total',*[sp.Matrix(x).rank() for x in (A,np.vstack([A,np.ones(29,int)]),M,np.vstack([M,np.ones(29,int)]))]); print('distinct seen',sum(A.sum(0)>0),'identical columns', [v for v in collections.defaultdict(list, {tuple(col):[a[j] for j in range(29) if np.array_equal(A[:,j],col)] for col in A.T}).values() if len(v)>1]); print('fixed total',sum(gp))
# Exhaust power-affine family; count after each equation, prime-only, nontrivial alternatives.
params=[(m,b,e) for e in range(1,28) if math.gcd(e,28)==1 for m in range(1,29) for b in range(29)]
P=np.array([[(m*pow(c,e,29)+b)%29 for c in range(29)] for m,b,e in params]); S=gp[P]@A.T; eq=S==target; print('models',len(P),'prefix survival',np.cumprod(eq,axis=1).sum(0),'single constraints',eq.sum(0)); print('exact mappings',[params[j] for j in np.flatnonzero(eq.all(1))]); print('leave one out',[(j+1,int(eq[:,np.arange(7)!=j].all(1).sum())) for j in range(7)])
prime=np.zeros(109*3008+1,bool); prime[ps]=1
pc=prime[S].sum(1); print('prime only histogram',np.bincount(pc,minlength=8),'all prime mappings',[params[j] for j in np.flatnonzero(pc==7)])
# 308 test: all 7 prime-index offsets including 308, both directions, continuous/page reset, all 64 F masks, use exact same search on shuffled controls.
h=raw(15); F=np.flatnonzero(h==0); lensH=[len(seq(p['text'])) for p in d[15]['pages']]; print('Hollow',len(h),lensH,'F',F+1,'sum',gp[h].sum(),'2029 index',sp.primepi(2029),'sum indices',ix.sum()); print('Wing sentence21 F',np.flatnonzero(s[20]==0)+1,'Hollow page counts factors',*[sp.factorint(l) for l in lensH]);
log=np.ones((29,29));
for i in [0,1,2,3,4,5,6,16,17]:
 r=decode(i);np.add.at(log,(r[:-1],r[1:]),1)
log=np.log(log/log.sum(1,keepdims=True));
def score(x):return log[x[...,:-1],x[...,1:]].mean(-1)
keys=[]; labels=[]
for start in ix:
 for reset in [False,True]:
  for mask in range(1<<len(F)):
   skip=np.zeros(len(h),bool);skip[F]=[(mask>>j)&1 for j in range(len(F))]; k=np.zeros(len(h),int); off=0; c=0
   for l in lensH:
    if reset:c=0
    ids=np.flatnonzero(~skip[off:off+l])+off;k[ids]=ps[start-1+c:start-1+c+len(ids)]-1;c+=len(ids);off+=l
   for sign in [-1,1]:keys.append(sign*k%29);labels.append((int(start),reset,mask,sign))
K=np.array(keys);scores=score((h+K)%29);best=scores.argmax(); sub=np.array([x[0]==308 for x in labels]); b308=scores[sub].max(); best308=np.flatnonzero(sub)[scores[sub].argmax()]; print('Hollow raw',score(h),'solved parable',score(decode(17)),'models',len(K),'best',labels[best],scores[best],'308 best',labels[best308],b308)
rng=np.random.default_rng(2029); counts=np.zeros(2,int); N=499
for i in range(N):
 r=h.copy();off=0
 for l in lensH:
  ids=np.arange(off,off+l);ids=ids[h[ids]!=0];r[ids]=rng.permutation(h[ids]);off+=l
 sc=score((r+K)%29);counts += [sc.max()>=scores[best],sc[sub].max()>=b308]
print('Hollow null exceed all and 308',counts,'of',N,'p',(counts+1)/(N+1))
# 7-value repeating keys derived from Wing, same fixed family both Hollow and Wing (no optimization beyond key phase/sign).
base=[target,ix,lens,target-1,target-lens,ix-1]; names=['prime sums','prime indices','lengths','totients','sum minus length','index minus one']; keys=[];labels=[]
for name,v in zip(names,base):
 for rev in [False,True]:
  for phase in range(7):
   for sign in [-1,1]:
    keys.append(sign*np.resize(np.roll(v[::-1] if rev else v,phase),len(h))%29);labels.append((name,rev,phase,sign))
K=np.array(keys);sc=score((h+K)%29); b=sc.argmax();hits=0
for i in range(N):
 r=h.copy();off=0
 for l in lensH:
  ids=np.arange(off,off+l);ids=ids[h[ids]!=0];r[ids]=rng.permutation(h[ids]);off+=l
 hits+=score((r+K)%29).max()>=sc[b]
print('Hollow 7-key models',len(K),'best',labels[b],sc[b],'null',hits,'of',N,'p',(hits+1)/(N+1))
# How often a prime-sum index matches ANY unsolved section rune count? exact and null on Wing only.
counts_sections={i:len(raw(i)) for i in range(7,16)}; targets={int(ps[n-1]) for n in counts_sections.values()}; print('section length prime targets',counts_sections,sorted(targets)); print('Wing checksum hits',[(j+1,int(v)) for j,v in enumerate(sums) if v in targets]); w=raw(12); edges=np.r_[0,np.cumsum(M.sum(1))]; pages=np.repeat([p['number'] for p in d[12]['pages']],[len(seq(p['text'])) for p in d[12]['pages']]); groups=[np.flatnonzero((pages==p)&(w!=0)) for p in np.unique(pages)]; N2=20000; hits=np.zeros(2,int); 
for _ in range(N2//500):
 mat=np.tile(w,(500,1))
 for g in groups:mat[:,g]=rng.permuted(mat[:,g],axis=1)
 v=np.add.reduceat(gp[mat],edges[:-1],axis=1);hits += [np.any(v==2029,axis=1).sum(),np.any(np.isin(v,list(targets)),axis=1).sum()]
print('Wing null any sentence 2029 or any section index',hits,'of',N2,'p',(hits+1)/(N2+1))
