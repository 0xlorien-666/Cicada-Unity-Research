# Standalone follow-up to the CRT audit; same recovered transcription.
import numpy as np, zipfile, json, math
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==9))); pages=[np.array([A.index(c) for c in p['text'] if c in A]) for p in d['pages']]; R=np.concatenate(pages); N=len(R); pos=np.arange(N); page=np.repeat(np.arange(8,15),list(map(len,pages)))
params=[(c,k) for c in [0,1,864] for k in [809,900,1717]]; groups=[np.flatnonzero((page==p)&(R!=0)) for p in range(8,15)]
I=[]; J=[]; T=[]
for c,k in params:
 dest=(k*(pos-c)+c)%N; m=dest!=pos; I.append(pos[m]);J.append(dest[m]); t=np.stack([pos,dest,dest[dest]],1); T.append(t[(t[:,0]<t[:,1])&(t[:,0]<t[:,2])]);
# Avoid double counting inverse map; each equality edge uniquely corresponds to one unordered pair for order-3 action.
def stat(x):
 res=[]
 for i,j,t in zip(I,J,T):
  a=x[:,i];b=x[:,j]; eq=(a==b)&(a!=0); q=x[:,t]; triple=(q[:,:,0]==q[:,:,1])&(q[:,:,1]==q[:,:,2])&(q[:,:,0]!=0);res.append(np.stack([eq.sum(1),triple.sum(1)],1))
 return np.stack(res,1)
o=stat(R[None])[0]; rng=np.random.default_rng(809); null=[]
for _ in range(100):
 m=np.tile(R,(100,1))
 for ids in groups:m[:,ids]=rng.permuted(m[:,ids],axis=1)
 null.append(stat(m))
null=np.concatenate(null);print('params origin,mult, equality,triple, means, tail counts /10000')
for i,p in enumerate(params):print(p,o[i].tolist(),null[:,i].mean(0).round(3).tolist(),(null[:,i]>=o[i]).sum(0).tolist())
i=params.index((1,809)); a=I[i];b=J[i];m=(R[a]==R[b])&(R[a]!=0);print('matched pairs within/across page',sum(m&(page[a]==page[b])),sum(m&(page[a]!=page[b])));print('pair counts by starting page',[(p,int(sum(m&(page[a]==p))),int(sum(page[a]==p))) for p in range(8,15)]);print('fixed positions 0based',pos[(809*(pos-1)+1)%N==pos].tolist());print('order3 cycles with 0,1,3 matches',np.bincount(((R[T[i]][:,[0,1,2]]==R[T[i]][:,[1,2,0]])&(R[T[i]]!=0)).sum(1),minlength=4).tolist());print('gcd roots-1',[(k,math.gcd(k-1,N)) for k in [809,900,1717]])
