import numpy as np,zipfile,json
from pathlib import Path
from collections import Counter
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip');A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==9)))
pages=[np.array([A.index(c) for c in p['text'] if c in A]) for p in d['pages']];R=np.concatenate(pages);N=len(R);pos=np.arange(N);G=np.array([i for i in range(N) if pow(i,6,N)==1]);base=np.zeros(N,int);unseen=set(pos);sizes=[]
while unseen:
 i=min(unseen);o=np.unique(i*G%N);base[o]=len(sizes);sizes.append(len(o));unseen-=set(o)
labels=np.array([base[(pos-o)%N] for o in (0,1)])
# Pearson-like heterogeneity and within-orbit collision rate; null preserves page inventories/F. No language model.
def stats(x):
 out=[]
 for lab in labels:
  c=np.stack([np.bincount((lab*29+r),minlength=24*29).reshape(24,29) for r in x]); c=c[:,:,1:]; n=c.sum(-1); f=c.sum(1); e=n[:,:,None]*f[:,None,:]/f.sum(1)[:,None,None]; dev=np.divide((c-e)**2,e,out=np.zeros_like(e,dtype=float),where=e>0).sum((1,2)); col=(c*(c-1)).sum((1,2));out.extend([dev,col])
 return np.stack(out,1)
ids=[];off=0
for a in pages:ids.append(np.flatnonzero(a!=0)+off);off+=len(a)
rng=np.random.default_rng(240216);obs=stats(R[None])[0];null=[]
for _ in range(100):
 x=np.tile(R,(100,1))
 for g in ids:x[:,g]=rng.permuted(x[:,g],axis=1)
 null.append(stats(x))
null=np.concatenate(null);print('orbit heterogeneity, collision (origin 0,1):',obs,'means',null.mean(0),'upper tails',(null>=obs).sum(0),'lower tails',(null<=obs).sum(0),'B',len(null))
# Address class explanation through CRT: one zero, each coordinate cosets of subgroup of size six.
print('CRT number of coordinate classes',[(q,1+(q-1)//6) for q in (7,13,19)])
print('F counts by orbit size for origins 0,1',[(o,Counter(np.array(sizes)[labels[o,R==0]])) for o in (0,1)])
