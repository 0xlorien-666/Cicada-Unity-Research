import numpy as np
exec(open('/mnt/data/hollow_audit.py').read().split('gp=np.array')[0])
a=np.array([A.index(c) for c in p54+p55 if c in A]); n=len(a)
# forward original reading: multiplier 14 for both lags.
def edges(d):
 i=np.arange(n-d); j=i+d; ok=(a[i]!=0)&(a[j]!=0); return i[ok],j[ok]
def hit(d):
 i,j=edges(d); ok=a[j]==14*a[i]%29; return i[ok],j[ok]
i,j=hit(88); k,l=hit(215)
print('88 pairs 1-based',list(zip(i+1,j+1))); print('215 pairs 1-based',list(zip(k+1,l+1)))
print('shared sources',np.intersect1d(i,k)+1,'shared targets',np.intersect1d(j,l)+1,'chain88then215',np.intersect1d(j,k)+1,'chain215then88',np.intersect1d(l,i)+1)
print('215-88',215-88,'215+88',215+88)
# fixed 88 matching endpoints, shuffle remaining within pages and keep F positions.
fixed=np.unique(np.r_[i,j]); hold=np.ones(n,bool);hold[fixed]=False
G=[np.flatnonzero((a!=0)&hold&(np.arange(n)<232)),np.flatnonzero((a!=0)&hold&(np.arange(n)>=232))]
# diamond: i -> i+88 and i -> i+215 under identical multiplier, implies equality of endpoints; also reverse shared target.
T=np.arange(n-215); valid=(a[T]!=0)&(a[T+88]!=0)&(a[T+215]!=0); T=T[valid]
V=np.arange(215,n); V=V[(a[V]!=0)&(a[V-88]!=0)&(a[V-215]!=0)]
q1,q2=edges(215); m=hold[q1]|hold[q2]; q1,q2=q1[m],q2[m]
e1,e2=edges(127); m2=hold[e1]|hold[e2]; e1,e2=e1[m2],e2[m2]
# equality across original lag127, and two diamond counts. Also test 303 with multiplier 14^2, all valid (only 5 opportunities).
C,D=edges(303)
def stats(q):
 return np.stack([ (q[:,q2]==14*q[:,q1]%29).sum(1), (q[:,e2]==q[:,e1]).sum(1), ((q[:,T+88]==14*q[:,T]%29)&(q[:,T+215]==14*q[:,T]%29)).sum(1), ((q[:,V]==14*q[:,V-88]%29)&(q[:,V]==14*q[:,V-215]%29)).sum(1), (q[:,D]==22*q[:,C]%29).sum(1)],axis=1)
o=stats(a[None])[0]; print('conditional stats lag215, equality127, fork, join, lag303',o,'valid',len(q1),len(e1),len(T),len(V),len(C)); rng=np.random.default_rng(884215);N=100000;count=np.zeros(5,int); sumv=np.zeros(5,int)
for _ in range(N//1000):
 q=np.tile(a,(1000,1))
 for g in G:q[:,g]=rng.permuted(q[:,g],axis=1)
 v=stats(q);count+=(v>=o).sum(0);sumv+=v.sum(0)
print('conditional tails',count,N,'means',sumv/N)
# Check whether 215 matches are concentrated cross-page, versus inside p54. Compare unconditioned null.
I,J=edges(215); cross=J>=232; print('215 within/cross hits',sum((a[J]==14*a[I]%29)&~cross),sum((a[J]==14*a[I]%29)&cross),'opportunities',sum(~cross),sum(cross))
# test full original lag 127 equality no conditioning
I,J=edges(127); print('unconditional 127 equality',sum(a[I]==a[J]),len(I))
# inspect fixed pairs actual numbers and whether equality at 127 is independent of fork/join.
print('same source pairs',[(int(t+1),int(t+89),int(t+216),int(a[t]),int(a[t+88])) for t in np.intersect1d(i,k)])
print('same target pairs',[(int(t-214),int(t-87),int(t+1),int(a[t-215]),int(a[t])) for t in np.intersect1d(j,l)])
# Page54 fixed, page55 shuffled. Test all possible cross-page lags with at least 40 valid pairs.
K=np.arange(1,308); Y=np.arange(232,308)[None,:]; X=Y-K[:,None]; m=(X>=0)&(X<232); X=np.clip(X,0,231); m &= (a[X]!=0)&(a[Y]!=0); keep=m.sum(1)>=40; K=K[keep]; X=X[keep];m=m[keep]; want=np.stack([14*a[X]%29,27*a[X]%29],axis=1)
def crossstat(q):return ((q[:,None,None,232:]==want[None])&m[None,:,None,:]).sum(-1)
obs=crossstat(a[None])[0]; rng=np.random.default_rng(215); h=np.flatnonzero((np.arange(308)>=232)&(a!=0)); runs=[];N=12000
for _ in range(N//200):
 q=np.tile(a,(200,1));q[:,h]=rng.permuted(q[:,h],axis=1);runs.append(crossstat(q))
runs=np.concatenate(runs);mu=runs[:2000].mean(0);sd=runs[:2000].std(0);z=(obs-mu)/np.maximum(sd,1e-8);nz=(runs[2000:]-mu)/np.maximum(sd,1e-8); k=np.where(K==215)[0][0];print('cross-page lag215 forward count z mean tail',obs[k,0],z[k,0],mu[k,0],(runs[2000:,k,0]>=obs[k,0]).sum(),10000); print('cross-page max z tail relative to lag215', (nz.max((1,2))>=z[k,0]).sum(),10000,'lags',len(K)); print('cross-page top',[(int(K[r]),[14,27][c],int(obs[r,c]),round(float(z[r,c]),3)) for r,c in [np.unravel_index(t,z.shape) for t in np.argsort(z.ravel())[-5:][::-1]]])
print('page55 lag215 matched positions',[int(v-231) for v in l]);print('page55 lag215 available positions',int(m[k].sum()));
