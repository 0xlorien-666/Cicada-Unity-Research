from pathlib import Path
import numpy as np
from itertools import product
R=Path(__file__).parent
exec((R/'hollow_mask_reconstruction.py').read_text().split('def rank')[0])
# A = later physical runes, B = earlier, as in the prior -2 experiment.
U,V=z.ravel()[::-1].reshape(2,4,16)
P=np.array([[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]])
G=b.reshape(16,16)
def echelon(a):
 a=np.array(a,dtype=np.int64)%29; j=0; piv=[]
 for i in range(a.shape[1]):
  inds=np.flatnonzero(a[j:,i]);
  if not len(inds): continue
  k=j+inds[0]; a[[j,k]]=a[[k,j]];a[j]=a[j]*pow(int(a[j,i]),-1,29)%29
  for k in range(len(a)):
   if k!=j:a[k]=(a[k]-a[k,i]*a[j])%29
  piv.append(i);j+=1
  if j==len(a):break
 return a,piv
def rank(a):return len(echelon(a)[1])
def inv(a):
 n=len(a);q,p=echelon(np.hstack([a,np.eye(n,dtype=int)]));assert p[:n]==list(range(n));return q[:,n:]
def d4(a):
 return [np.rot90(a,k) for k in range(4)]+[np.rot90(a.T,k) for k in range(4)]
print('Ranks U V stacked',rank(U),rank(V),rank(np.vstack([U,V])))
print('Ranks U,V residual, printed p15, printed p49-51',rank(U),rank(V),rank(V+2*U),rank(P),rank(G))
# No fitted coefficients: p15 operates on row addresses, 256-byte grid on column addresses.
# Test observed arrays both with and without the fixed value multiplier.
Ls=[('identity',np.eye(4,dtype=int))]
for j,p in enumerate(d4(P)):
 for nm,m in [('raw',p),('3301-minus',3301-p)]:
  Ls.append((f'{nm}-{j}',m%29))
  if rank(m)==4: Ls.append((f'{nm}-{j}-inverse',inv(m)))
Rs=[('identity',np.eye(16,dtype=int))]
for j,g in enumerate(d4(G)):
 Rs.extend([(f'grid-{j}',g%29),(f'grid-{j}-inverse',inv(g))])
# For each choice, an exact row-space consistency test independent of the left coefficient matrix.
print('Row-space ranks stacked for right maps',[(name,rank(np.vstack([U@g%29,V]))) for name,g in Rs])
models=[];pred=[];uv=U.ravel();vv=V.ravel()
for (ln,l),(gn,g),m in product(Ls,Rs,[1,27]):
 if ln==gn=='identity':continue
 models.append((ln,gn,m));pred.append((m*l@U@g%29).ravel())
D=np.array(pred);hits=D==vv
print('Explicit nonidentity models',len(D),'best total',int(hits.sum(1).max()),'baseline',int(sum(vv==27*uv%29)))
for mask in [np.arange(64)<32,np.arange(64)%2==0]:
 s=hits[:,mask].sum(1);j=s.argmax();print('train-test',models[j],int(s[j]),int(hits[j,~mask].sum()),'ties',int(sum(s==s[j])))
# Synthetic positive control: known operation with independent matrices recovers all 64.
T=Ls[1][1]@U@Rs[1][1]%29;assert rank(Ls[1][1])==4;assert np.array_equal(inv(Ls[1][1])@T@inv(Rs[1][1])%29,U)
print('positive control inverse reconstruction',int(sum((inv(Ls[1][1])@T@inv(Rs[1][1])%29).ravel()==uv)))
# Preserve the exact thirteen matches, permute only unmatched inventory and forbid new matches.
rng=np.random.default_rng(20261214);hit=vv==27*uv%29;idx=np.flatnonzero(~hit);n=0;tail=0;null=[]
while n<2000:
 q=rng.permuted(np.tile(vv[idx],(512,1)),axis=1);q=q[np.all(q!=27*uv[idx]%29,axis=1)]
 for v in q:
  c=vv.copy();c[idx]=v;m=int((D==c).sum(1).max());null.append(m);n+=1
  if n==2000:break
print('conditional inventory null max median',float(np.median(null)),'tail',sum(np.array(null)>=hits.sum(1).max()),n)
# Compare the actual full book note's p57 prime totals with supplied audio tag, a fixed cross-artifact equation.
from sympy import factorint
print('Parable audio tag factors',factorint(1595277641),'product check',1259*1031*1229)
