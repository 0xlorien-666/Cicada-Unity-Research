from pathlib import Path
import numpy as np
from itertools import permutations, product
from collections import Counter
from scipy.stats import hypergeom
R=Path(__file__).parent
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0])
a,c=z.ravel()[::-1].reshape(2,64);t=27*a%29; idx=np.arange(64)
counts=lambda x:np.bincount(x,minlength=29)
ca,cb=counts(t),counts(c);upper=np.minimum(ca,cb).sum();print('inventory ceiling',upper,'unmatched at least',64-upper,'identity',sum(t==c))
print('surplus predicted',[(i,int(x)) for i,x in enumerate(ca-cb) if x>0]);print('surplus actual',[(i,int(-x)) for i,x in enumerate(ca-cb) if x<0]);print('inventory overlap original unmapped',np.minimum(counts(a),cb).sum())
# global affine symbol map, with completely free permutation: inventory upper bound only
mx=[]
for m in range(1,29):
 for k in range(29):mx.append((int(np.minimum(counts((m*a+k)%29),cb).sum()),m,k))
print('best inventory overlaps all affine',sorted(mx,reverse=True)[:12]);print('rank of fixed multiplier ceiling',1+sum(x[0]>upper for x in mx))
# test geometric families, mapping source indices to destination indices
families={}
for h,w in [(4,16),(8,8),(2,32)]:
 p=[]
 for dy,dx,sy,sx in product(range(h),range(w),[1,-1],[1,-1]):
  for swap in range(2 if h==w else 1):
   y,x=idx//w,idx%w
   if swap:y,x=x,y
   p.append(((sy*y+dy)%h)*w+(sx*x+dx)%w)
 families[f'{h}x{w} torus']=np.unique(p,axis=0)
families['linear mod64']=np.array([(m*idx+k)%64 for m in range(1,64,2) for k in range(64)])
bits=(idx[:,None]>>np.arange(6))&1
bp=np.array([bits[:,p]@(1<<np.arange(6)) for p in permutations(range(6))]);families['bit perm + XOR']= (bp[:,None,:]^idx[None,:,None]).reshape(-1,64)
# one deterministic train / test split, interleaved columns, preserves all rows
train=idx%2==0
for name,ps in families.items():
 hit=c[ps]==t; sc=hit.sum(1); tr=hit[:,train].sum(1);te=hit[:,~train].sum(1);w=np.argmax(tr)
 print(name,'size',len(ps),'best',sc.max(),'num best',sum(sc==sc.max()),'identity',sum(t==c),'train best',tr[w],'heldout',te[w],'heldout range among train ties',te[tr==tr[w]].min(),te[tr==tr[w]].max(),'best permutation',ps[sc.argmax()].tolist())
# Count how many extra pairs a free permutation could rescue while retaining fixed points.
hit=t==c; print('ceiling with identity hits held fixed',sum(hit)+np.minimum(counts(t[~hit]),counts(c[~hit])).sum())
# Conditional null: keep original 13 hit addresses and their values, randomize other entries preserving their inventories and forbid new identity hits via rejection.
rng=np.random.default_rng(20261214); others=np.flatnonzero(~hit); template=c.copy(); sims=[];attempt=0
while len(sims)<1000:
 n=1000; rr=np.argsort(rng.random((n,len(others))),axis=1);cand=c[others][rr];good=np.all(cand!=t[others],axis=1);attempt+=n
 for row in cand[good]:
  v=template.copy();v[others]=row;sims.append(v)
  if len(sims)==1000:break
sims=np.array(sims);print('conditional controls',len(sims),'attempts',attempt)
# geometrical families combined; bit family bigger, compute via batched matrix multiplication of onehot if necessary; straightforward 46k*64*1000 ~3b operations; use smaller for bit controls.
for name,ps in families.items():
 N=100 if name=='bit perm + XOR' else 1000
 actual=(c[ps]==t).sum(1); obs=actual.max();obs_non=(c[ps][:,~hit]==t[~hit]).sum(1).max(); null=[];null_non=[]
 for row in sims[:N]:
  matches=row[ps]==t;null.append(matches.sum(1).max());null_non.append(matches[:,~hit].sum(1).max())
 print('conditional',name,'N',N,'overall obs',obs,'p >=',sum(np.array(null)>=obs),'mean',np.mean(null),'nonidentity positions obs',obs_non,'p >=',sum(np.array(null_non)>=obs_non),'mean',np.mean(null_non))
# General global bijection preserves frequency histogram even when symbols relabelled.
print('arbitrary global symbol bijection + arbitrary permutation ceiling',np.minimum(np.sort(counts(a)),np.sort(cb)).sum());print('sorted positive multiplicities A',sorted(counts(a)[counts(a)>0].tolist()),'B',sorted(cb[cb>0].tolist()))
# Conditional permutation on the residual addresses alone: retain all 13 matches, move the other 51.
# 51 is 3*17; test that geometry plus every invertible modular-affine address map.
k=len(others);ii=np.arange(k);from math import gcd
p=np.array([(m*ii+j)%k for m in range(k) if gcd(m,k)==1 for j in range(k)])
q=[]
for dy,dx,sy,sx in product(range(3),range(17),[1,-1],[1,-1]):q.append(((sy*(ii//17)+dy)%3)*17+(sx*(ii%17)+dx)%17)
q=np.unique(q,axis=0)
for name,ps in [('residual linear mod51',p),('residual 3x17 torus',q)]:
 y=t[others];x=c[others];h=x[ps]==y;tot=h.sum(1);tr=h[:,::2].sum(1);te=h[:,1::2].sum(1);w=tr.argmax();obs=tot.max();null=np.array([(row[others][ps]==y).sum(1).max() for row in sims]);print(name,len(ps),'extra max',obs,'training',tr[w],'holdout',te[w],'null >=',sum(null>=obs),'/',len(null),'null mean',null.mean(),'max ties',sum(tot==obs),'train ties',sum(tr==tr[w]),'heldout range',te[tr==tr[w]].min(),te[tr==tr[w]].max())
