import zipfile,json,numpy as np
from sympy import primerange
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip')
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110)))
P={p['number']:p['text'] for n in sorted(z.namelist()) if n.endswith('section.json') and int(n.split('/')[-2][:3])>=7 for p in json.loads(z.read(n))['pages']}
seq=lambda s:np.array([A.index(c) for c in s if c in A],int)
x={p:seq(P[p]) for p in (22,32,33,39)}
D={p:np.diff(np.r_[seq(P[p-1])[-1],x[p]])%29 for p in x}
# 10 instructions = relative row shifts mod11; 2 tag = starting phase and D4 orientation. No refitting either instruction.
# test both ends, ordinary or GP residues, row or column shifts, both directions; compare remaining p22 and p33 grids, transfer same geometry to p39.
# First 60 cells train; remainder held out. Compare p33 against rearranged p22, then p39 against rearranged p33. Controls scramble instructions only (preserve actual payloads).
base=np.arange(121).reshape(11,11); T=np.array([np.rot90(base,k).ravel() for k in range(4)]+[np.rot90(base[:,::-1],k).ravel() for k in range(4)])
models=[(a,b,m,n,axis,s) for a in range(2) for b in range(2) for m in range(2) for n in range(2) for axis in range(2) for s in (1,-1)]
ix=np.array(models); ar=np.stack([x[22][:10],x[22][-10:]])[ix[:,0]]; br=np.stack([x[33][91:93],x[33][-2:]])[ix[:,1]]
aa=np.stack([x[22][10:],x[22][:121]])[ix[:,0]];bb=np.stack([x[33][93:],x[33][91:212]])[ix[:,1]];cc=x[39][119:]
# also report physical word boundary status of candidate trim
print('p22 first/last 10', [''.join(A[i] for i in a) for a in [x[22][:10],x[22][-10:]]]); print('p33 first/last 2', [''.join(A[i] for i in a) for a in [x[33][91:93],x[33][-2:]]]);print('p33 both alternatives are whole two-rune words; first alternative red, last black. p22 both trims split a word.')
def maps(a,b):
 # a,b shape B,models,10/2
 a=np.where(ix[None,:,2,None],gp[a],a); b=np.where(ix[None,:,3,None],gp[b],b)
 shifts=(b[:,:,0,None]+np.concatenate([np.zeros((*a.shape[:2],1),int),np.cumsum(a,axis=-1)],axis=-1)*ix[None,:,5,None])%11
 rr=base.ravel()//11;col=base.ravel()%11
 rowmap=rr*11+(col+shifts[:,:,rr])%11; colmap=((rr+shifts[:,:,col])%11)*11+col
 p=np.where(ix[None,:,4,None],colmap,rowmap)
 return np.take_along_axis(p,T[b[:,:,1]%8],axis=-1)
def evals(a,b,AA,BB,CC):
 p=maps(a,b); sa=np.take_along_axis(np.broadcast_to(AA[None,:,:],p.shape),p,-1)==BB[None,:,:]; sb=np.take_along_axis(np.broadcast_to(BB[None,:,:],p.shape),p,-1)==CC[None,None,:]; train=sa[:,:,:60].sum(-1);i=train.argmax(1);ii=np.arange(len(i));return np.c_[train[ii,i],sa[:,:,60:].sum(-1)[ii,i],sb.sum(-1)[ii,i]],i
rng=np.random.default_rng(22333912)
for name,AA,BB,CC in [('raw',aa,bb,cc),('written differences',np.stack([D[22][10:],D[22][:121]])[ix[:,0]],np.stack([D[33][93:],D[33][91:212]])[ix[:,1]],D[39][119:])]:
 obs,i=evals(ar[None,:,:],br[None,:,:],AA,BB,CC); null=[]
 for _ in range(100):
  n=100
  # shuffle 10 tag positions, plus swap two tag runes; same shuffled instruction ordering shared across models
  pa=np.argsort(rng.random((n,10)),axis=1);pb=np.argsort(rng.random((n,2)),axis=1)
  a=ar[:,pa].transpose(1,0,2);b=br[:,pb].transpose(1,0,2)
  t,_=evals(a,b,AA,BB,CC);null.extend(t)
 null=np.array(null);print(name,'models',len(models),'winning model (p22 trim,p33 trim,10 GP?,2 GP?,axis,sign)',models[i[0]],'train/holdout/transfer',obs[0].tolist(),'null means',null.mean(0),'p', (1+(null>=obs).sum(0))/(len(null)+1))
