import numpy as np,zipfile,json,re
from pathlib import Path
root=Path(__file__).parent
z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in z.namelist() if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
seq=lambda t:np.array([a.index(c) for c in t if c in a],int)
X={p:seq(t) for p,t in sorted(P.items())}; W={p:[seq(w) for w in re.split(r'[-.<>0-9]+',t) if len(seq(w))] for p,t in P.items()}
I=np.array([-1]+[(x*x+pow(x,-2,29))%29 for x in range(1,29)])
R=np.flatnonzero(~np.isin(np.arange(29),[0,1,12,17,28])); B=20000;rng=np.random.default_rng(42103)
# The test excludes exact equality and all exceptional states. A randomization relabels the six ordinary groups,
# preserving their parity profiles and every observed movement pair (including any additive structure).
T=np.tile(I,(B+1,1))
for b in [0,1]:
 r=R[R%2==b]; T[1:,r]=I[r][np.argsort(rng.random((B,len(r))),axis=1)]
models={}
def add(name,u,v,p):
 u=np.asarray(u);v=np.asarray(v);m=(u!=v)&np.isin(u,R)&np.isin(v,R)
 if name not in models:models[name]=np.zeros((2,29,29),int)
 np.add.at(models[name][int(p>=28)],(u[m],v[m]),1)
for p,x in X.items():
 d=np.diff(x)%29
 for lag in [1,5,11,28]:
  if len(d)>lag:add('movement lag '+str(lag),d[:-lag],d[lag:],p)
 for w in W[p]:
  d=np.diff(w)%29
  if len(d)>=2:add('adjacent movements in parity '+str(w.sum()%2)+' words',d[:-1],d[1:],p)
  if len(d)>5:add('lag 5 movements in parity '+str(w.sum()%2)+' words',d[:-5],d[5:],p)
  # Nonzero five-step net movements, disjoint consecutive windows entirely inside one word.
  if len(w)>10:
   g=(w[5:]-w[:-5])%29
   add('consecutive 5-step blocks parity '+str(w.sum()%2),g[:-5],g[5:],p)
print('Runes',sum(map(len,X.values())),'pages',len(X),'within-page movements',sum(max(0,len(x)-1) for x in X.values()))
mask=(T[:,:,None]==T[:,None,:]); M=np.stack(list(models.values()))
N=np.einsum('bij,khij->bkh',mask,M,optimize=True)
Z=(N-N[1:].mean(0))/np.maximum(N[1:].std(0),1e-12)
A=N.sum(2); Zall=(A-A[1:].mean(0))/np.maximum(A[1:].std(0),1e-12)
mx=np.max(abs(Zall[1:]),axis=1)
print('name | eligible | observed | null mean | family p | half z')
for j,(name,c) in enumerate(models.items()):
 print(name,int(c.sum()),int(A[0,j]),round(A[1:,j].mean(),3),round((1+sum(mx>=abs(Zall[0,j])))/(B+1),5),Z[0,j].round(3).tolist())
# Select largest absolute standardized discrepancy in one half; require the sign and feature to predict the other half.
for tr in [0,1]:
 j=np.argmax(abs(Z[0,:,tr])); sign=np.sign(Z[0,j,tr]); obs=sign*Z[0,j,1-tr]
 jj=np.argmax(abs(Z[1:,:,tr]),axis=1); ss=np.sign(Z[1:,:,tr][np.arange(B),jj]); v=ss*Z[1:,:,1-tr][np.arange(B),jj]
 print('split',tr,'selected',list(models)[j],'train z',round(Z[0,j,tr],3),'validation signed z',round(obs,3),'selection-aware p',round((1+sum(v>=obs))/(B+1),5))
# Exact obstruction to an additive invariant: translations act transitively; compare with reflection about an arbitrary centre.
# Map inverse/negation on movement index only. Show how many shifts preserve the entire partition.
print('global additive translations preserving the partition', [s for s in range(29) if np.array_equal(I[:,None]==I[None,:],I[(np.arange(29)+s)%29][:,None]==I[(np.arange(29)+s)%29][None,:])])
