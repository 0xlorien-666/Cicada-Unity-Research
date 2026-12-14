from pathlib import Path
import numpy as np
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}; N=[11,17,21,25,41,44]; X=np.array([P[p] for p in N]); multi=[2,12,21,22,25,27,28]
counts=np.ones((29,29))
for i in solved:
 r=decode(i);np.add.at(counts,(r[:-1],r[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True)); sc=lambda v:log[v[...,:-1],v[...,1:]].mean(-1)
w=np.array([-1,1,-1,1,-1,1]); masks=[]
for m in [np.arange(1,8),np.arange(7,0,-1)]:
 t=np.zeros(29,int);t[multi]=m;masks.append(t)
# Each digraph selects a nonempty subset of its own three branch values, at same row and column. Non-digraphs unchanged.
def models(x):
 a=x.reshape(6,7,3,13);out=[]
 for t in masks:
  m=t[a]
  for rep,op in [(a,'sum indices'),(gp[a],'sum primes'),(a,'xor indices')]:
   v=np.zeros_like(a)
   for j in range(3):
    val=np.where((m>>j)&1,rep[:,:,j:j+1,:],0)
    v=v^val if op=='xor indices' else v+val
   y=np.where(m,v%29,a).reshape(6,273);out.append(y)
 return np.array(out)
def eval(x):
 y=models(x);return sc(y),sc((y*w[None,:,None]).sum(1)%29)
obs,alt=eval(X);print('raw page scores',sc(X).round(5).tolist());print('models rows rank forward then reverse, sum index, sum prime, xor index');print('page scores',obs.round(5).tolist());print('alternating scores',alt.round(5).tolist());print('best individual',np.unravel_index(obs.argmax(),obs.shape),obs.max(),'best alternating',alt.argmax(),alt.max())
rng=np.random.default_rng(7313);hits=np.zeros(2,int);B=999
for _ in range(B):
 x=X.copy()
 for i in range(6):
  j=np.flatnonzero(x[i]!=0);x[i,j]=rng.permutation(x[i,j])
 v,u=eval(x);hits += [v.max()>=obs.max(),u.max()>=alt.max()]
print('controls >= best, individual and alternating',hits.tolist(),'/',B)
