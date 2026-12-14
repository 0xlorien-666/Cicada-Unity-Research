import zipfile,json,re,numpy as np
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
W={p:[np.array([a.index(c) for c in w if c in a],int) for w in re.split(r'[-.<>0-9]+',t)] for p,t in P.items()}; W={p:[w for w in ws if len(w)] for p,ws in W.items()}; X={p:np.concatenate(w) if w else np.array([],int) for p,w in W.items()}
E=[0,1,12,17,28]; O=np.full(29,-1); V=np.full(29,-1); rows=[]
for x in range(1,29):
 if x in E or O[x]>=0:continue
 row=[x,-x%29,pow(x,-1,29),-pow(x,-1,29)%29];j=len(rows);rows.append(row)
 for k,y in enumerate(row): O[y]=j;V[y]=k
R=np.flatnonzero(O>=0); o=O[R];v=V[R];print('runes',sum(map(len,X.values())),'words',sum(map(len,W.values())),'orbits',rows,'exceptions',E)
# Compare parity effects on nonidentity pairs only, exclude known lag11 +15.
C=np.zeros((2,2,2,29,29),int)
for p,ws in W.items():
 h=int(p>=28)
 for w in ws:
  if len(w)<6:continue
  u=w[:-5];t=w[5:];m=(O[u]>=0)&(O[t]>=0)&(u!=t);np.add.at(C[0,h,w.sum()%2],(u[m],t[m]),1)
 x=X[p]
 if len(x)>11:
  u=x[:-11];t=x[11:];m=(O[u]>=0)&(O[t]>=0)&(u!=t)&((t-u)%29!=15);np.add.at(C[1,h,p%2],(u[m],t[m]),1)
C=C[...,R,:][...,R]; D=C.sum((-1,-2));print('denominators lag,half,parity',D.tolist())
# 7 nonoverlapping / marginal predicates on regular alphabet, tested as a family.
def masks(o,v):
 q=v[:,None]^v[None,:];s=o[:,None]==o[None,:]
 return np.stack([s,s&(q==1),s&(q==2),s&(q==3),q&1==0,q&2==0,(q==0)|(q==3)])
# XOR 3 is parity of two symmetry bits; equal third bit = XOR 0 or 3.
labels=['same orbit','negation within orbit','inverse within orbit','negative inverse within orbit','sign-bit agreement','inverse-bit agreement','XOR-bit agreement']
def stats(o,v):
 m=masks(o,v);n=np.einsum('abcpq,kpq->abck',C,m,optimize=True);rate=n/D[...,None]; pooled=n.sum(1)/D.sum(1)[...,None];return n,rate[:,:,1]-rate[:,:,0],pooled[:,1]-pooled[:,0]
n,half,obs=stats(o,v);print('counts lag,half,parity,feature',n.tolist())
rng=np.random.default_rng(421);B=20000;null=np.empty((B,2,7));even=np.flatnonzero(R%2==0);odd=np.flatnonzero(R%2==1)
for b in range(B):
 perm=np.arange(24);perm[even]=rng.permutation(even);perm[odd]=rng.permutation(odd);null[b]=stats(o[perm],v[perm])[2]
mean=null.mean(0);sd=null.std(0);zz=(obs-mean)/sd; zn=(null-mean)/sd;mx=np.max(abs(zn),axis=(1,2));
for i,lag in enumerate([5,11]):
 for j,l in enumerate(labels):
  print('lag',lag,l,'odd-even pp',round(obs[i,j]*100,3),'halves',np.round(half[i,:,j]*100,3).tolist(),'null pp',round(mean[i,j]*100,3),'z',round(zz[i,j],3),'family p',round((1+sum(mx>=abs(zz[i,j])))/(B+1),5))
# Test exceptions at first/last rune of multi-rune words, preserving page order via circular offset of exception mask.
# Two groups: F and the four other exceptional states. Do not reuse F as evidence for other four.
obs2=np.zeros((2,2),int);null2=np.zeros((B,2,2),int);ends=np.zeros(2,int)
for p,ws in W.items():
 x=X[p];N=len(x)
 if not N:continue
 starts=np.cumsum([0]+[len(w) for w in ws]); ix=[starts[:-1][np.diff(starts)>1],(starts[1:]-1)[np.diff(starts)>1]];sh=rng.integers(N,size=B)
 for j,i in enumerate(ix):
  ends[j]+=len(i)
  for k,group in enumerate([[0],[1,12,17,28]]):
   b=np.isin(x,group);obs2[k,j]+=b[i].sum();null2[:,k,j]+=b[(i[None,:]+sh[:,None])%N].sum(1)
mu=null2.mean(0);sd=null2.std(0);zs=(obs2-mu)/sd;max2=abs((null2-mu)/sd).max((1,2));print('endpoint opportunities',ends.tolist(),'observed F/other rows first/last cols',obs2.tolist(),'expected',mu.tolist(),'adjusted p',[[float((1+sum(max2>=abs(zs[i,j])))/(B+1)) for j in range(2)] for i in range(2)])
