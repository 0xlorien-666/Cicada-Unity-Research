import numpy as np, zipfile,json
from pathlib import Path
from collections import Counter
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==9))); pages=[np.array([A.index(c) for c in p['text'] if c in A]) for p in d['pages']]; R=np.concatenate(pages); N=len(R); pos=np.arange(N); page=np.repeat(np.arange(8,15),list(map(len,pages))); rng=np.random.default_rng(80991)
G=sorted({pow(809,a,N)*pow(900,b,N)%N for a in range(3) for b in range(3)}); print('subgroup',G,'ratio',900*pow(809,-1,N)%N,'ratio residues',[900*pow(809,-1,N)%p for p in [7,13,19]])
roots=[k for k in range(N) if pow(k,3,N)==1]; K=[k for k in roots if k!=1 and k<pow(k,-1,N)]; D=np.array([(k*(pos-1)+1)%N for k in K]); M=D!=pos; print('first rune indices',R[:12].tolist(),'first F',np.where(R==0)[0][:12].tolist())
def metrics(x):
 a=x[:,None,:]; b=x[:,D]; return ((a==b)&(a!=0)&M).sum(-1)
o=metrics(R[None])[0]; groups=[np.flatnonzero((page==p)&(R!=0)) for p in range(8,15)]; null=[]
for _ in range(100):
 x=np.tile(R,(100,1))
 for ids in groups:x[:,ids]=rng.permuted(x[:,ids],axis=1)
 null.append(metrics(x))
null=np.concatenate(null); mu=null.mean(0); sd=null.std(0); print('directions k inverse in subgroup observed null mean tail z')
for k,inv,v,m,p,s in zip(K,[pow(k,-1,N) for k in K],o,mu,(null>=o).sum(0),(o-mu)/sd):print(k,inv,k in G,int(v),round(m,3),int(p),round(s,3))
# exclude discovered direction: test aggregate of three other subgroup directions
sel=np.array([k in G and k!=809 for k in K]); a=o[sel].sum(); b=null[:,sel].sum(1); print('group aggregate excluding 809',a,b.mean(),sum(b>=a),len(b))
# three nonzero CRT coords: isolate full units versus other points. See whether match count concentrated in one of 48 cosets of full order27 subgroup.
k=809; dest=(k*(pos-1)+1)%N; t=np.stack([pos,dest,dest[dest]],1);t=t[(t[:,0]<t[:,1])&(t[:,0]<t[:,2])]; q=R[t]; same=(q==np.roll(q,-1,axis=1))&(q!=0); print('triple match counts',Counter(same.sum(1)))
