from pathlib import Path
import numpy as np
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import product
multi=[2,12,21,22,25,27,28]
# The selector hypotheses are specified uniformly for every section. Prime index pairs fixed from earlier work.
pairs=[(1,13),(13,17),(17,41),(174,464)]
counts=np.ones((29,29))
for i in solved:
 r=decode(i);np.add.at(counts,(r[:-1],r[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True));score=lambda r:log[r[...,:-1],r[...,1:]].mean(-1)
# Direct branch selection or toggle on digraph; shared or branch-local counter; plus/minus totient.
def test(r):
 m=np.isin(r,multi).astype(int); t=np.arange(len(r)); out=[]; labels=[]
 for sel,name in [(m,'digraph selects'),(np.cumsum(m)%2,'digraph toggles')]:
  for u,v in pairs:
   for flip,local,sign in product([0,1],[0,1],[-1,1]):
    b=sel^flip; j=np.where(b,np.cumsum(b)-1,np.cumsum(1-b)-1) if local else t
    k=ps[np.where(b,v-1,u-1)+j]-1
    out.append((r+sign*k)%29);labels.append((name,u,v,flip,local,sign))
 return np.array(out),labels
rng=np.random.default_rng(779); B=199
for i in range(7,16):
 r=raw(i); v,labels=test(r); s=score(v); b=s.argmax(); lens=[len(q) for _,_,q in page_arrays(i)];hits=0
 for j in range(B):
  x=r.copy(); off=0
  for l in lens:
   ids=np.arange(off,off+l);ids=ids[r[ids]!=0];x[ids]=rng.permutation(r[ids]);off+=l
  hits+=score(test(x)[0]).max()>=s[b]
 print(i,'raw',round(float(score(r)),5),'best',round(float(s[b]),5),labels[b],'controls',hits,'/',B,flush=True)
# Positive controls: direct rune bigrams for correct vs decoded using this switch family.
for i in [1,3,5,16]:
 r=raw(i);v,labels=test(r);print('positive control',i,'correct',round(float(score(decode(i))),5),'best switch',round(float(score(v).max()),5),'exact',bool(np.any(np.all(v==decode(i),axis=1))))
