import zipfile,json,numpy as np,sympy as sp
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'cicada_tools-main.zip'); a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(i):return np.array([a.index(c) for p in d[i]['pages'] for c in p['text'] if c in a])
c=np.ones((29,29))
for i in [2,4,6]:
 s=seq(i);np.add.at(c,(s[:-1],s[1:]),1)
log=np.log(c/c.sum(1,keepdims=True)); ps=np.array(list(sp.primerange(2,2000000))); rng=np.random.default_rng(421)
def score(s):return log[s[..., :-1],s[...,1:]].mean(-1)

from collections import Counter
# use held-out solved page 57, train on direct LP1 sections
s=seq(16); ix=np.arange(len(s))-(np.arange(len(s))>=56); k=(ps[ix]-1)%29;k[56]=0
print('positive control',score(s),score((s-k)%29),score(seq(17)))
print('checksum',sp.factorint(1595277641),[(p,sp.primepi(p)) for p in [1259,1031,1229]])
for i in [13,15]:
 s=seq(i);n=len(s);t=np.arange(n); f=np.flatnonzero(s==0); lens=[sum(c in a for c in p['text']) for p in d[i]['pages']]; page=np.repeat(np.arange(len(lens)),lens)
 switches={'page parity':page%2,'rune parity':t%2,'F toggle':np.cumsum(s==0)%2,'four-state':(t//2)%2,'mirror half':(t>=n/2).astype(int),'wedge parity':np.resize([1,7,1,3,5,5,1],n)%2,'digit parity':np.resize([17,13,55,1],n)%2}
 keys=[];labels=[]
 def add(v,label):
  for sign in [-1,1]:
   keys.append(sign*(ps[np.asarray(v,dtype=int)]-1)%29);labels.append((label,sign))
 for u,v in [(13,17),(174,464),(29,41),(17,41),(13,82)]:
  for name,b in switches.items():
   for flip in [0,1]:
    b2=b^flip
    for stride in [1,7,13,17]:
     for local in [False,True]:
      j=np.where(b2,np.cumsum(b2)-1,np.cumsum(1-b2)-1) if local else t
      add(np.where(b2,v-1,u-1)+stride*j,('branch',u,v,name,flip,stride,local))
 for mod in [29,60,109,420,1680,3301]:
  for seed in [1,13,17,29,41,174,464]:
   x=(seed-1)%mod; indices=[]
   for _ in t:indices.append(x);x=(int(ps[x])-1)%mod
   add(indices,('recursive',mod,seed))
 K,idx=np.unique(np.array(keys,dtype=np.int16),axis=0,return_index=True);L=[labels[j] for j in idx]
 def ev(x):return score((K+x)%29)
 sc=ev(s);j=sc.argmax();hits=0
 # For F-toggle candidates, shuffling non-F runes leaves selector unchanged.
 for _ in range(39):
  x=s.copy();off=0
  for l in lens:
   ids=np.arange(off,off+l);ids=ids[s[ids]!=0];x[ids]=rng.permutation(s[ids]);off+=l
  hits+=ev(x).max()>=sc[j]
 print('section',i,'keys',len(K),'raw',score(s),'best',sc[j],L[j],'controls',hits,'/39',flush=True)
 # inspect exact checksum matches for full candidate sums, without claiming expected targets
 primes=np.array(list(sp.primerange(2,110))); vals=primes[(K+s)%29].sum(1)
 print('raw sum',primes[s].sum(),'candidate range',vals.min(),vals.max(),'prime sums',sum(sp.isprime(int(v)) for v in vals),'best sum',vals[j],flush=True)
