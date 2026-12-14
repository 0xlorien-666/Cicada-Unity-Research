from pathlib import Path
import numpy as np
from math import comb,factorial
from fractions import Fraction
R=Path(__file__).parent
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0])
ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1]; A0,B0=r[ids].reshape(2,4,16);u=A0.ravel();v=B0.ravel();hit=v==27*u%29
rng=np.random.default_rng(55291214)
print('fixed hit',int(hit.sum()),'paired index distance',np.unique(ids[:64]-ids[64:]),'physical source addresses zero based',ids[:64][hit].tolist())
# Exact rook polynomial for identical-symbol blocks; factorial moments followed by inclusion-exclusion.
n=len(u); target=27*u%29;coeff=[1]
for symbol in range(29):
 a=int((target==symbol).sum());b=int((v==symbol).sum());q=[comb(a,j)*comb(b,j)*factorial(j) for j in range(min(a,b)+1)]
 new=[0]*(len(coeff)+len(q)-1)
 for i,x in enumerate(coeff):
  for j,y in enumerate(q):new[i+j]+=x*y
 coeff=new
moment=[Fraction(x*factorial(n-j),factorial(n)) for j,x in enumerate(coeff)]
prob=[sum(((-1)**(j-k)*comb(j,k)*moment[j] for j in range(k,len(moment))),Fraction(0)) for k in range(len(moment))]
assert sum(prob)==1 and min(prob)>=0
print('exact fixed core mean',float(moment[1]),'P>=13',float(sum(prob[13:])), 'P=13',float(prob[13]))
params=np.array([(a,b) for a in range(1,29) for b in range(29)])
pred=(params[:,0,None]*u+params[:,1,None])%29
h=pred==v;sc=h.sum(1);order=np.argsort(-sc,kind='stable');print('affine best',[(params[j].tolist(),int(sc[j])) for j in order[:12]])
print('split affine training/holdout',[(params[j].tolist(),int(h[j,s].sum()),int(h[j,t].sum()),int((h[:,s].sum(1)==h[j,s].sum()).sum())) for s,t in [(slice(0,32),slice(32,64)),(slice(32,64),slice(0,32))] for j in [h[:,s].sum(1).argmax()]])
for s,t in [(slice(0,32),slice(32,64)),(slice(32,64),slice(0,32))]:
 hs=h&~hit; j=hs[:,s].sum(1).argmax();print('second affine train/test on residual',params[j].tolist(),int(hs[j,s].sum()),int(hs[j,t].sum()),int((~hit[s]).sum()),int((~hit[t]).sum()))
N=100000;stats={k:[] for k in ['within row shuffle','independent row cyclic shift','shared cyclic shift','row-pair swap within column']}
for _ in range(N//1000):
 q=np.tile(B0,(1000,1,1));a=A0[None,:,:]
 qq=rng.permuted(q,axis=2);stats['within row shuffle'].extend((qq==27*a%29).sum((1,2)))
 ix=(np.arange(16)[None,None,:]+rng.integers(16,size=(1000,4,1)))%16;qq=np.take_along_axis(q,ix,axis=2);stats['independent row cyclic shift'].extend((qq==27*a%29).sum((1,2)))
 ix=np.argsort(rng.random(q.shape),axis=1);qq=np.take_along_axis(q,ix,axis=1);stats['row-pair swap within column'].extend((qq==27*a%29).sum((1,2)))
stats['shared cyclic shift']=[int((np.roll(B0,i,axis=1)==27*A0%29).sum()) for i in range(16)]
for name,vals in stats.items():print('structured control',name,'mean',np.mean(vals),'tail',int(np.sum(np.array(vals)>=13)),len(vals),'max',max(vals))
row_scores=np.array([[(np.roll(B0[i],s)==27*A0[i]%29).sum() for s in range(16)] for i in range(4)]);ss=np.zeros(1,dtype=int)
for row in row_scores:ss=(ss[:,None]+row[None,:]).ravel()
print('exact independent cyclic shifts',int((ss>=13).sum()),len(ss), 'row zero scores',row_scores[:,0].tolist(),'row maxima',row_scores.max(1).tolist(),'zero-phase ranks',[(int(sum(row>row[0]))+1,int(sum(row==row[0]))) for row in row_scores])
# Scan all 4x16 windows of vertical lag-4 match plane, all 28 multipliers (inverses included).
lo=np.arange(308).reshape(14,22)[:-4];hi=lo+88;mult=np.arange(1,29,dtype=np.int16)
def scan(q):
 x=q[:,lo]; y=q[:,hi]; h=(x[:,None,:,:]==y[:,None,:,:]*mult[None,:,None,None]%29)&(y[:,None,:,:]!=0)
 c=np.pad(h.astype(np.int16),((0,0),(0,0),(1,0),(1,0))).cumsum(2,dtype=np.int16).cumsum(3,dtype=np.int16)
 return c[:,:,4:,16:]-c[:,:,:-4,16:]-c[:,:,4:,:-16]+c[:,:,:-4,:-16]
obs=scan(r[None])[0];mx=obs.max();print('window scan count',obs.size,'observed max',int(mx),'winning multiplier, row, col',[(int(i+1),int(j),int(k)) for i,j,k in np.argwhere(obs==mx)],'core count',int(obs[26,3,3]),'core fixed rank',int((obs[26]>obs[26,3,3]).sum()+1))
for mode in ['page','local29']:
 groups=[]
 for l,e in [(0,232),(232,308)]:
  for k in range(l,e,(e-l if mode=='page' else 29)):
   g=np.arange(k,min(e,k+(e-l if mode=='page' else 29)));groups.append(g[r[g]!=0])
 tails=[0,0];null=[];N2=12000
 for _ in range(N2//100):
  q=np.tile(r,(100,1))
  for g in groups:q[:,g]=rng.permuted(q[:,g],axis=1)
  scores=scan(q);m=scores.max((1,2,3));null.extend(m.tolist());tails[0]+=int(sum(m>=mx));tails[1]+=int(sum(scores[:,26,3,3]>=13))
 print('window family control',mode,'mean max',np.mean(null),'tail max',tails[0],N2,'tail fixed',tails[1],N2,'max',max(null))
# Rigorous Bonferroni upper bound for the full affine family (selected geometry only).
# P(X>=k) = sum_j>=k (-1)^(j-k) C(j-1,k-1) E[C(X,j)].
from collections import Counter
fall=[factorial(64-j) for j in range(65)]; den=factorial(64);total=0;bestp=[]
for a,b in params:
 target=(int(a)*u+int(b))%29;co=[1]
 for k in range(29):
  na=int(sum(target==k));nb=int(sum(v==k));q=[comb(na,j)*comb(nb,j)*factorial(j) for j in range(min(na,nb)+1)];out=[0]*(len(co)+len(q)-1)
  for i,x in enumerate(co):
   for j,y in enumerate(q):out[i+j]+=x*y
  co=out
 tail=sum((-1)**(j-13)*comb(j-1,12)*co[j]*fall[j] for j in range(13,len(co)));assert tail>=0
 total+=tail;bestp.append(tail/den)
print('exact union bound all 812 affine maps selected core',total/den,'largest individual tail',max(bestp))
# Wider control: every linear displacement and contiguous 64-pair window, with fixed multiplier -2.
# This is a different geometry, not a test of the same peeled core.
def linscan(q):
 best=np.zeros(len(q),dtype=int);bestlag=np.zeros(len(q),dtype=int);beststart=np.zeros(len(q),dtype=int)
 for lag in range(1,245):
  x=q[:,:-lag];y=q[:,lag:];h=((x==27*y%29)|(y==27*x%29))&(x!=0)&(y!=0) # both directions, count as a union (disjoint for nonzero)
  s=np.pad(h.astype(np.int16),((0,0),(1,0))).cumsum(1,dtype=np.int16);w=s[:,64:]-s[:,:-64];ix=w.argmax(1);m=w[np.arange(len(q)),ix];im=m>best;best[im]=m[im];bestlag[im]=lag;beststart[im]=ix[im]
 return best,bestlag,beststart
print('all linear lags, either direction union, observed',tuple(x.tolist() for x in linscan(r[None])))
# same search on 4000 controls
for mode in ['page','local29']:
 groups=[]
 for l,e in [(0,232),(232,308)]:
  stride=e-l if mode=='page' else 29
  for k in range(l,e,stride):
   g=np.arange(k,min(e,k+stride));groups.append(g[r[g]!=0])
 znull=[]
 for _ in range(40):
  q=np.tile(r,(100,1))
  for g in groups:q[:,g]=rng.permuted(q[:,g],axis=1)
  znull.extend(linscan(q)[0])
 obsmax=linscan(r[None])[0][0];print('all lag window null',mode,'observed',obsmax,'mean',np.mean(znull),'tail',int(sum(np.array(znull)>=obsmax)),len(znull))
# Additional model: arbitrary one-to-one substitution, learned on half, tested on other.
from scipy.optimize import linear_sum_assignment
def counts(a,b):return np.bincount(a*29+b,minlength=29**2).reshape(29,29)
def subfit(a,b):
 c=counts(a,b);ii,jj=linear_sum_assignment(-c);mapping=np.zeros(29,dtype=int);mapping[ii]=jj;return mapping,c
m,c=subfit(u,v);print('full fitted permutation',int(sum(m[u]==v)))
for s,t in [(slice(0,32),slice(32,64)),(slice(32,64),slice(0,32))]:
 m,c=subfit(u[s],v[s]);known=c[u[t],m[u[t]]]>0;ok=m[u[t]]==v[t];print('permutation train/holdout',int(sum(m[u[s]]==v[s])),int(sum(ok)),int(sum(ok&known)),int(sum(known)))
# At the exploratory lag25 peak, show forward/reverse counts separately.
lag=25;st=67;x=r[st:st+64];y=r[st+lag:st+lag+64];valid=(x!=0)&(y!=0)
print('lag25 exploratory peak both directions separated',int(sum((x==27*y%29)&valid)),int(sum((y==27*x%29)&valid)))
# Model-free equality of known plaintext if additive key relation K_B=-2K_A held.
# residual v+2u must encode P_B+2P_A, not necessarily a single plaintext stream.
print('residual zeros',int(sum((v+2*u)%29==0)),'residual distinct',len(set((v+2*u)%29)))
