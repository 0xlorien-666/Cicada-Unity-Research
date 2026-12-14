import zipfile,json,re,numpy as np
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
a='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages'] if p['number']<56}
E=[0,1,12,17,28]; V=np.full(29,-1); O=V.copy(); rows=[]
for x in range(1,29):
 if x in E or O[x]>=0:continue
 row=[x,-x%29,pow(x,-1,29),-pow(x,-1,29)%29];j=len(rows);rows.append(row)
 for k,y in enumerate(row): O[y]=j;V[y]=k
X={p:np.array([a.index(c) for c in t if c in a],int) for p,t in P.items()}
# Candidate: one of four non-F exceptional states encodes the two-bit XOR of the ordinary runes in preceding/following segment or nearest k ordinary runes.
# Exclude F from targets, retain it as a delimiter. Keep page boundaries fixed. No crossing a page.
labels=['previous gap','next gap']+[f'{d} {k} regular' for d in ['previous','next'] for k in [1,5,11,28]]
pp=[];tt=[];ff=[];lengths=[]
for p,x in X.items():
 e=np.flatnonzero(V[x]<0); normal=V[x[V[x]>=0]]; nreg=np.r_[0,np.cumsum(V[x]>=0)]
 for j,i in enumerate(e):
  if x[i]==0:continue
  gaps=[V[x[(e[j-1]+1 if j else 0):i]],V[x[i+1:(e[j+1] if j+1<len(e) else len(x))]]]
  n=nreg[i]; fs=[int(np.bitwise_xor.reduce(g)) if len(g) else -1 for g in gaps]
  for d in [-1,1]:
   for k in [1,5,11,28]:
    g=normal[n-k:n] if d==-1 and n>=k else normal[n:n+k] if d==1 and len(normal)-n>=k else []
    fs.append(int(np.bitwise_xor.reduce(g)) if len(g) else -1)
  pp.append(p);tt.append(E.index(x[i])-1);ff.append(fs);lengths.append([len(g) for g in gaps])
p=np.array(pp); y=np.array(tt); F=np.array(ff); lens=np.array(lengths); h=p>=28
# Model learns one mapping of four marker states to four XOR states, testing all 24 bijections on training half only.
from itertools import permutations
maps=np.array(list(permutations(range(4)))); B=10000; rng=np.random.default_rng(421)
# page-preserving permutation of marker identities, fixed F and all ordinary rune sequences. Null preserves local page frequencies.
Y=np.tile(y,(B+1,1))
for pg in np.unique(p):
 ix=np.flatnonzero(p==pg);Y[1:,ix]=y[ix][np.argsort(rng.random((B,len(ix))),axis=1)]
# For both directions choose mapping by train agreement; compare to expected agreement computed from shuffled controls, family max.
obs=[]; null=[]
print('pages',len(X),'runes',sum(map(len,X.values())),'exception counts',[(i,sum((x==i).sum() for x in X.values())) for i in E]);print('ordinary orbit rows',rows)
for j,label in enumerate(labels):
 valid=F[:,j]>=0; scores=[]; details=[]
 for train in [~h,h]:
  tr=valid&train;te=valid&~train
  # 16 joint count cells; each permutation score via matrix product
  def counts(mask):
   return np.stack([((Y[:,mask]==v)&(F[mask,j]==b)).sum(1) for v in range(4) for b in range(4)],axis=1)
  M=np.stack([(maps[:,v]==b) for v in range(4) for b in range(4)],axis=0).astype(int)
  A=counts(tr)@M; C=counts(te)@M; k=A.argmax(1); S=C[np.arange(B+1),k];scores.append(S);details.append((int(tr.sum()),int(te.sum()),int(S[0]),maps[k[0]].tolist()))
 S=scores[0]+scores[1];obs.append(S[0]);null.append(S[1:]);print(label,'n',valid.sum(),'hits',S[0],'null mean',round(S[1:].mean(),2),'p',round((1+sum(S[1:]>=S[0]))/(B+1),5),'split details',details)
null=np.array(null).T;obs=np.array(obs);mu=null.mean(0);sd=null.std(0);zz=(obs-mu)/sd; mx=((null-mu)/sd).max(1)
print('family adjusted',[(l,round(float(v),3),round((1+sum(mx>=v))/(B+1),5)) for l,v in zip(labels,zz)])
# Distinguish delimiter vs checksum: compare gap length and XOR distribution for all markers (including F) to page-matched random boundaries, keeping each gap intact by rotating marker labels above. No claim of genuine ECC.
print('regular run lengths immediately before non-F markers: median',np.median(lens[:,0]),'zero',sum(lens[:,0]==0),'max',max(lens[:,0]))
# positive control, independent synthetic marker identities = fixed inverse mapping of preceding segment XOR, 80% fidelity; demonstrate same heldout mapping algorithm can recover.
j=0; valid=F[:,j]>=0; syn=y.copy(); syn[valid]=np.array([2,0,3,1])[F[valid,j]]; corrupt=valid&(rng.random(len(y))<.2);syn[corrupt]=rng.integers(4,size=sum(corrupt));s=0
for train in [~h,h]:
 tr=valid&train;te=valid&~train;k=np.argmax((maps[:,syn[tr]]==F[tr,j]).sum(1));s+=(maps[k,syn[te]]==F[te,j]).sum()
print('planted 80% + random checksum control',s,'/',valid.sum())
