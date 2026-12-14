import numpy as np, zipfile,json
from pathlib import Path
from sympy import prime
root=Path(__file__).parent
Z=zipfile.ZipFile(root/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
D={int(n.split('/')[-2][:3]):json.loads(Z.read(n)) for n in Z.namelist() if n.endswith('section.json')}
P={p['number']:np.array([A.index(c) for c in p['text'] if c in A],dtype=int) for i in range(7,18) for p in D[i]['pages']}; book=np.concatenate([P[i] for i in range(56)]); ids=np.repeat(np.arange(56),[len(P[i]) for i in range(56)])
N=8671;s=book[848:9519]; page=ids[848:9519]; gp=np.array([int(prime(i+1)) for i in range(29)])%29
U,V,W=np.indices((13,23,29)); a=np.arange(N); M=np.empty((13,23,29),int);M[a%13,a%23,a%29]=a
assert len(np.unique(M))==N
cross=M[:,(V[0]==0)|(W[0]==0)];assert cross.shape==(13,51)
print('cross shape',cross.shape,'remaining',cross.size,'first-axis zero plane non-cross',M[0,1:,1:].size)
print('CRT basis',M[1,0,0],M[0,1,0],M[0,0,1]); print('cross origins',M[:,0,0].tolist())
# Data prediction from boundary values in same coordinate slice, or all three planes by inclusion/exclusion.
# Include both absolute rune and GP residue representations. Two fixed address conventions.
def evaluate(q):
 out=[]
 for origin in [0,1]:
  x=q[..., (M-origin)%N]; d=(np.roll(q,-1,axis=-1)-q)%29; dd=d[..., (M-origin)%N]
  for X in [x,gp[x],dd]:
   t=X[...,1:,1:,1:]; uv=X[...,1:,1:,0][...,None]; uw=X[...,1:,0,1:][...,None,:]; vw=X[...,0,1:,1:][...,None,:,:]; u=X[...,1:,0,0][...,None,None]; v=X[...,0,1:,0][...,None,:,None]; w=X[...,0,0,1:][...,None,None,:]; o=X[...,0,0,0][...,None,None,None]
   preds=[uv+uw-u,uv+vw-v,uw+vw-w,uv+uw+vw-u-v-w+o]
   for z in preds:out.append(np.sum(t==z%29,axis=(-3,-2,-1)))
  # Cross pair tests: same-axis opposed pairs; fixed +12, +24, identity, and negation. Raw/differential.
  for X in [x,dd]:
   l=np.concatenate([X[..., :,1:12,0], X[..., :,0,1:15]],axis=-1);r=np.concatenate([X[..., :, -1:-12:-1,0],X[..., :,0,-1:-15:-1]],axis=-1)
   for k in [0,12,24]:out.append(np.sum((r-l)%29==k,axis=(-2,-1)))
   out.append(np.sum((r+l)%29==0,axis=(-2,-1)))
 return np.stack(out,axis=-1)
names=[]
for o in [0,1]:
 for r in ['index','GP','forward diff']:
  for f in ['same u slice','same v slice','same w slice','all planes']:names.append((o,r,f))
 for r in ['index','forward diff']:
  for f in ['equal','+12','+24','negation']:names.append((o,r,'cross '+f))
obs=evaluate(s);rng=np.random.default_rng(663); B=3000;null=[];groups=[np.flatnonzero(page==p) for p in np.unique(page)]
for k in range(0,B,50):
 q=np.tile(s,(50,1))
 for i in groups:
  q[:,i]=s[i[(np.arange(len(i))[None,:]+rng.integers(0,len(i),(50,1)))%len(i)]]
 null.append(evaluate(q))
n=np.concatenate(null); mu=n.mean(0);std=n.std(0);z=(obs-mu)/std;zs=(n-mu)/std
for name,k,m,zz in zip(names,obs,mu,z): print(name,int(k),round(m,2),round(zz,3))
i=np.argmax(abs(z));print('strongest absolute standardized departure',names[i],obs[i],mu[i],z[i],'uncorrected',(1+sum(abs(zs[:,i])>=abs(z[i])))/(B+1),'family',(1+sum(np.max(abs(zs),axis=1)>=abs(z[i])))/(B+1))
# Are 50-position crosses themselves useful for the +12 differential mirror? fixed order by axes with paired signs.
# Test +12 and -12 by log likelihood, not exact equality (plaintext difference remains unknown).
primes=np.array([int(prime(i+1)) for i in range(5000)]) if False else None
print('All tests use pagewise circular rotations of span slices; no independent confirmation implied.')
