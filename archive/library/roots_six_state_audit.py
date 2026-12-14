import numpy as np, zipfile,json, math
from collections import Counter
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==9)))
pages=[np.array([A.index(c) for c in p['text'] if c in A]) for p in d['pages']]; R=np.concatenate(pages); N=len(R); p=np.arange(N); assert N==1729
G=[i for i in range(N) if pow(i,6,N)==1]; H=[i for i in G if pow(i,3,N)==1]; J=[i for i in G if pow(i,2,N)==1]
order=lambda a:next(k for k in [1,2,3,6] if pow(a,k,N)==1)
print('six roots count',len(G),'three',len(H),'two',len(J),'orders',Counter(map(order,G)))
print('binary multipliers',J,'809 times binary',[(b,b*809%N) for b in J]);print('modular coordinates',[(q,[a for a in range(q) if pow(a,6,q)==1]) for q in (7,13,19)])
# Each order-six root is product of unique order-dividing-three and order-dividing-two roots.
assert len(set(a*b%N for a in H for b in J))==216
unseen=set(p); orbits=[]
while unseen:
 x=min(unseen); o=np.unique(np.array(G)*x%N);orbits.append(o);unseen-=set(o)
print('orbit distribution',sorted(Counter(map(len,orbits)).items()),'orbits',len(orbits),'total',sum(map(len,orbits)))
# Inverse transforms produce identical equality counts; retain one representative.
K=[a for a in G if a!=1 and a<=pow(a,-1,N)]; print('independent inverse classes',len(K))
# Origins preselected for this round: manuscript beginning, and previous winning origin 1.
labels=[(o,a) for o in (0,1) for a in K]; D=np.array([(a*(p-o)+o)%N for o,a in labels]); mask=D!=p
ix=[(o,a) for o,a in labels if o==1 and a in [min((b*809)%N,pow((b*809)%N,-1,N)) for b in J]]; ix=[labels.index(k) for k in ix];print('809 mixed family',[(labels[i]) for i in ix])
obs=((R==R[D])&(R!=0)&mask).sum(1)
ids=[]; off=0
for x in pages:
 ids.append(np.flatnonzero(x!=0)+off);off+=len(x)
rng=np.random.default_rng(2161729); B=3000; null=[]
for _ in range(B//20):
 x=np.tile(R,(20,1))
 for g in ids:x[:,g]=rng.permuted(x[:,g],axis=1)
 null.append(((x[:,None,:]==x[:,D])&(x[:,None,:]!=0)&mask).sum(-1))
null=np.concatenate(null);mu=null[:1000].mean(0);sd=null[:1000].std(0); zz=(obs-mu)/sd; ns=(null[1000:]-mu)/sd
for i in np.argsort(zz)[-10:][::-1]:print('top',labels[i], 'order',order(labels[i][1]),'observed',obs[i],'mean',round(mu[i],2),'z',round(zz[i],3),'fixed tail',int(sum(ns[:,i]>=zz[i])))
print('overall max tail',sum(ns.max(1)>=zz.max()),len(ns))
for k in [2,3,6]:
 jj=np.array([i for i,(o,a) in enumerate(labels) if order(a)==k]); i=jj[zz[jj].argmax()];print('order family',k,'best',labels[i],obs[i],round(zz[i],3),'max tail',sum(ns[:,jj].max(1)>=zz[i]),len(ns))
for i in ix:print('809 mix',labels[i],order(labels[i][1]),obs[i],round(mu[i],2),round(zz[i],3))
# pooled count of all nontrivial mixed-order transforms, at origin 1.
for name,jj in [('all order6 origin1',[i for i,(o,a) in enumerate(labels) if o==1 and order(a)==6]),('809 family excluding 809',[i for i in ix if labels[i][1]!=809]),('binary at origin1',[i for i,(o,a) in enumerate(labels) if o==1 and order(a)==2])]:
 o=obs[jj].sum(); n=null[1000:,jj].sum(1);print('pooled',name,o,round(n.mean(),2),'high tail',sum(n>=o),'of',len(n))
