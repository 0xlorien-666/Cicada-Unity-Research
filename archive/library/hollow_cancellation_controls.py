from pathlib import Path
import numpy as np
from math import comb,factorial
from fractions import Fraction
R=Path(__file__).parent
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0])
ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1];u,v=r[ids].reshape(2,64);tar=27*u%29;hit=v==tar;q=(v+2*u)%29
# Exact joint rook polynomial, keeping only per-symbol hit counts 0 or 1.
# coefficient of X^j Y^13, multiplied by (64-j)! / 64!, is the probability of exactly 13 all-distinct hits.
dp={(0,0):1};poly=[1]
for k in range(29):
 a=int(sum(tar==k));b=int(sum(v==k));rk=[comb(a,j)*comb(b,j)*factorial(j) for j in range(min(a,b)+1)];out={};co=[0]*(len(poly)+len(rk)-1)
 for (j,h),x in dp.items():
  for i,y in enumerate(rk):
   for m in range(min(1,i)+1):
    if h+m<=13:out[(j+i,h+m)]=out.get((j+i,h+m),0)+x*y*comb(i,m)*(-1)**(i-m)
 for j,x in enumerate(poly):
  for i,y in enumerate(rk):co[j+i]+=x*y
 dp=out;poly=co
num=sum(x*factorial(64-j) for (j,h),x in dp.items() if h==13);den=sum((-1)**(j-13)*comb(j,13)*x*factorial(64-j) for j,x in enumerate(poly) if j>=13)
print('exact conditional all distinct given 13 matches',float(Fraction(num,den)), 'max distinct possible',sum((np.bincount(tar,minlength=29)>0)&(np.bincount(v,minlength=29)>0)), 'possible repeated matches by symbol',[(k,int(sum(tar==k)),int(sum(v==k))) for k in range(29) if min(sum(tar==k),sum(v==k))>=2]);print('conditional exact event numerator',float(Fraction(num,factorial(64))))
# Full lag test with fixed multiplier and direction. Permute within pages or blocks of 29, retaining F positions.
rng=np.random.default_rng(20261214);N=5000
for mode in ['page','local29']:
 groups=[]
 for a,b in [(0,232),(232,308)]:
  step=b-a if mode=='page' else 29
  for i in range(a,b,step):
   g=np.arange(i,min(b,i+step));groups.append(g[r[g]!=0])
 maxima=[];fixed=[]
 for j in range(0,N,100):
  s=np.tile(r,(100,1))
  for g in groups:s[:,g]=rng.permuted(s[:,g],axis=1)
  h=np.stack([((s[:,:-d]==27*s[:,d:]%29)&(s[:,d:]!=0)).sum(1) for d in range(1,245)],axis=1)
  maxima.extend(h.max(1));fixed.extend(h[:,87]);
 print('full lag controls',mode,'max>=18',sum(np.array(maxima)>=18),N,'fixed88>=18',sum(np.array(fixed)>=18),N,'max mean',np.mean(maxima),'fixed mean',np.mean(fixed))
# Analyze affine residual language scores under row inventory preserving shuffle, using same training selection on each control.
import textblob
L=['F','U','TH','O','R','C','G','W','H','N','I','J','EO','P','X','S','T','B','E','M','L','NG','OE','D','A','AE','Y','IA','EA'];mp={s.lower():i for i,s in enumerate(L)};mp.update(k=5,q=5,v=1,z=15)
def enc(s):
 out=[];i=0
 while i<len(s):
  ch=s[i:i+2] if s[i:i+2] in mp else s[i];i+=len(ch)
  if ch in mp:out.append(mp[ch])
 return np.array(out,int)
counts=np.ones((29,29))*10
for l in next(Path(textblob.__file__).parent.rglob('en-spelling.txt')).read_text().splitlines():
 p=l.split()
 if len(p)==2 and p[1].isdigit():
  t=enc(p[0]);np.add.at(counts,(t[:-1],t[1:]),int(p[1]))
log=np.log2(counts/counts.sum(1,keepdims=True)*29);params=np.array([(a,b) for a in range(1,29) for b in range(29)]);maps=(params[:,0,None]*np.arange(29)+params[:,1,None])%29
# Evaluate using lookup tables on observed adjacent ordered pairs: faster and keeps row structure.
lookup=log[maps[:,:,None],maps[:,None,:]].reshape(812,841)
def scores(x):
 z=x.reshape(-1,4,16);pairs=z[:,:,:-1]*29+z[:,:,1:];tr=lookup[:,pairs[:,:2].reshape(len(z),30)].mean(2);te=lookup[:,pairs[:,2:].reshape(len(z),30)].mean(2);ix=tr.argmax(0);return tr[ix,np.arange(len(z))],te[ix,np.arange(len(z))]
t0,t1=scores(q[None]);vals=[]
for i in range(50):
 z=rng.permuted(np.tile(q.reshape(1,4,16),(100,1,1)),axis=2);vals.extend(scores(z)[1])
print('residual affine language row shuffle holdout',float(t1[0]),'null mean',np.mean(vals),'tail',sum(np.array(vals)>=t1[0]),len(vals))
