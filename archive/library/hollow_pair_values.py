import numpy as np, sympy as s
exec(open('/mnt/data/hollow_audit.py').read().split('gp=np.array')[0]);a=np.array([A.index(c) for c in p54+p55 if c in A]);gp=np.array(list(s.primerange(2,110)));z=a[np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()][::-1];u=z[:64]; l=z[64:]; v=27*u%29; hit=v==l;header=z[:7];rng=np.random.default_rng(128);n=200000
# For 13 forced match positions, relative weights of exact match subsets are products of falling factorials of lower frequencies. Importance weighting uniformly sampled subsets yields distribution of 13-subsets of matches (not exact 13). Randomly arrange residual and reject any additional matches, obtaining exact-13 conditional controls by importance weighting. Top half fixed.
from math import factorial
f=np.bincount(l,minlength=29); ft=np.zeros((29,14));ft[:,0]=1
for i in range(1,14):ft[:,i]=ft[:,i-1]*np.maximum(0,f-i+1)
# compute per selected set stats including exact coverage, source GP sums; evaluate all controls, weighted using falling factorials. exact 13 by rejection of extra matches.
def stats(q):
 us=u[q];vs=v[q];du=(np.diff(np.sort(us,axis=1),axis=1)!=0).sum(1)+1;cov=((us[:,:,None]==header)|(vs[:,:,None]==header)).any(1).sum(1); both=(np.isin(us,header).sum(1)+np.isin(vs,header).sum(1)); delta=np.abs(gp[us].sum(1)-gp[vs].sum(1));return np.column_stack([du,cov,both,delta])
obs=stats(np.flatnonzero(hit)[None])[0];print('obs distinct, header union, total header hits, abs GP sum diff',obs,'sums',gp[u[hit]].sum(),gp[l[hit]].sum()); ws=0.;w2=0.; tails=np.zeros(5);uni=np.zeros(5);accepted=0
for _ in range(n//1000):
 q=np.argsort(rng.random((1000,64)),axis=1)[:,:13]; st=stats(q); t=np.column_stack([st[:,0]>=obs[0],st[:,1]>=obs[1],st[:,2]>=obs[2],st[:,3]<=obs[3],(st[:,0]>=obs[0])&(st[:,1]>=obs[1])]);uni+=t.sum(0)
 counts=(v[q][:,:,None]==np.arange(29)).sum(1);w=ft[np.arange(29)[None],counts].prod(1);good=np.flatnonzero(w>0)
 for i in good:
  # shuffle remaining lower inventory uniformly, accept if no extra match. weighted subsets then give exact conditional distribution
  remaining=np.repeat(np.arange(29),f-counts[i]);other=np.ones(64,bool);other[q[i]]=False
  if np.any(rng.permutation(remaining)==v[other]):w[i]=0
  else:accepted+=1
 ws+=w.sum();w2+=(w*w).sum();tails+=(w[:,None]*t).sum(0)
print('uniform positions rates',uni/n);print('conditional exact13 weighted rates',tails/ws,'accepted',accepted,'effective sample size',ws*ws/w2)
print('header present in upper',[(int(x),int(np.sum(u[hit]==x)),int(np.sum(l[hit]==x))) for x in header]);print('missing input for header 15/25', [(int(x),int(14*x%29)) for x in header]);
