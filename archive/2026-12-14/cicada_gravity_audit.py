from pathlib import Path
import numpy as np
from itertools import product
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
ids=np.arange(729).reshape(9,9,9)
# Non-wrapping axial tubes, as in a box with a floor. No orientation selected from data.
tubes=np.stack([np.moveaxis(ids,k,-1).reshape(81,9) for k in range(3)])
# Ascending vs descending along each axis; rank correlation also detects partial settling.
i,j=np.triu_indices(9,1)
def metrics(y):
 a=y[...,tubes]; d=a[...,j]-a[...,i]
 sign=np.sign(d).sum(axis=(-1,-2))/(81*36)
 monotone=((np.diff(a,axis=-1)>=0).all(-1)|(np.diff(a,axis=-1)<=0).all(-1)).sum(-1)
 dist=np.abs(np.diff(a,axis=-1)).mean(axis=(-1,-2))
 # Local clumping, global ordering, individual tube ordering, exact sorted tubes
 absorder=np.abs(np.sign(d).sum(-1)).mean(-1)/36
 return np.stack([np.abs(sign),monotone,absorder,-dist],axis=-1)
def allmetrics(y):
 return np.stack([metrics(y),metrics(P[y]-4*y)],axis=-3)
actual=allmetrics(x)
print('axes x,y,z in array order. metrics abs pooled Kendall, sorted tubes, mean abs per-tube Kendall, negative adjacent distance')
print('index',actual[0].tolist()); print('residual',actual[1].tolist())
rng=np.random.default_rng(3301); bounds=np.cumsum([0]+[sum(c in A for c in p) for p in pages]); n=10000
for block in [1,3,9]:
 sims=[]
 for _ in range(n):
  y=x.copy()
  for a,b in zip(bounds[:-1],bounds[1:]):
   if block==1:
    k=np.flatnonzero(x[a:b]!=0)+a;y[k]=rng.permutation(y[k])
   else:
    # preserve exact blocks and page inventory; F positions can move for block tests
    q=(b-a)//block*block; y[a:a+q]=rng.permutation(y[a:a+q].reshape(-1,block)).ravel()
  sims.append(allmetrics(y))
 v=np.array(sims); mean=v.mean(0); sd=v.std(0); sd=np.where(sd==0,1,sd)
 z=(actual-mean)/sd; zz=(v-mean)/sd
 print('block',block,'means',mean.round(4).tolist(),'local tail',((v>=actual).mean(0)).round(4).tolist(),'best z',z.max(),'max-family p',((zz.max(axis=(1,2,3)))>=z.max()).mean(),'best coordinate',np.unravel_index(z.argmax(),z.shape))
# verify positive control sorts all 81 tubes in the first axis
s=x.copy(); s[tubes[0]]=np.sort(s[tubes[0]],axis=-1);print('sorted synthetic control',allmetrics(s)[0,0].tolist())
print('actual sorted tube counts',actual[0,:,1].astype(int).tolist(), 'of 81 per axis')
