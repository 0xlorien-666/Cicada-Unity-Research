import numpy as np, zipfile,json
from pathlib import Path
from scipy.fft import rfft,irfft
from collections import Counter
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])==9))); pages=[np.array([A.index(c) for c in p['text'] if c in A]) for p in d['pages']]; R=np.concatenate(pages); N=len(R); pos=np.arange(N); page=np.repeat(np.arange(8,15),list(map(len,pages))); rng=np.random.default_rng(8092026)
K=809; dest=(K*(pos-1)+1)%N; b=(1-K)%N; t=np.stack([pos,dest,dest[dest]],1);t=t[(t[:,0]<t[:,1])&(t[:,0]<t[:,2])]; assert len(t)==576
inv=pow(K,-1,N); orig=((np.arange(N)*pow(1-K,-1,N))%N)
def scan(x):
 y=(x[:,None,:]==np.arange(1,29)[None,:,None]).astype(np.float32)
 a=rfft(y[:,:,pos*inv%N],axis=-1); f=rfft(y,axis=-1); v=np.rint(irfft((a.conj()*f).sum(1),n=N,axis=-1)).astype(int); return v-(x[:,orig]!=0)
s=scan(R[None])[0]; direct=sum((R==R[dest])&(R!=0)&(pos!=dest)); assert s[b]==direct==89,(s[b],direct)
print('all 1729 origins max, rank, top:',s.max(),sum(s>=s[b]),[(int(orig[i]),int(s[i])) for i in np.argsort(s)[-12:][::-1]],flush=True)
i=pos[pos!=dest]; j=dest[i]; match=(R[i]==R[j])&(R[i]!=0); print('CRT strata (zero coordinate count, matches, edges)',[(n,int(sum(match&(np.sum([(i-1)%p==0 for p in (7,13,19)],axis=0)==n))),int(sum(np.sum([(i-1)%p==0 for p in (7,13,19)],axis=0)==n))) for n in range(3)],flush=True)
print('same mod91 roots',[(k,k%19,pow(k,-1,N)) for k in range(N) if pow(k,3,N)==1 and k%91==K%91],flush=True)
groups=[np.flatnonzero((page==p)&(R!=0)) for p in range(8,15)]
def metrics(x):
 q=x[:,t]; ok=(q!=0).all(-1); g=x[:,i]; h=x[:,j]; eq=(g==h)&(g!=0); return np.stack([eq.sum(1), (ok&(q.sum(-1)%29==0)).sum(1), (ok&(q.prod(-1)%29==1)).sum(1), (eq&(page[i]!=page[j])).sum(1)],1)
obs=metrics(R[None])[0];print('fixed metrics equality, triple sum0, triple product1, crosspage equality',obs.tolist(),flush=True)
for mode in ['shuffle','rotate','block8']:
 all_s=[];all_m=[]
 for _ in range(100):
  x=np.tile(R,(10,1))
  for ids in groups:
   if mode=='shuffle':x[:,ids]=rng.permuted(x[:,ids],axis=1)
   elif mode=='rotate': x[:,ids]=R[ids[(np.arange(len(ids))[None,:]+rng.integers(len(ids),size=(10,1)))%len(ids)]]
   else:
    blocks=[ids[a:a+8] for a in range(0,len(ids),8)]
    for row in x:row[ids]=R[np.concatenate([blocks[v] for v in rng.permutation(len(blocks))])]
  ss=scan(x);all_s.append(np.stack([ss[:,b],ss.max(1)],1));all_m.append(metrics(x))
 ss=np.concatenate(all_s); mm=np.concatenate(all_m);print(mode,'fixed & max scan means',ss.mean(0).round(3).tolist(),'tails >=89', (ss>=89).sum(0).tolist(),'metric means',mm.mean(0).round(3).tolist(),'tails',(mm>=obs).sum(0).tolist(),'B',len(ss),flush=True)
