import numpy as np, zipfile,json,itertools,re
from sympy import primerange
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'; gp=np.array(list(primerange(2,110))); exc=[0,1,12,17,28]; d={int(n.split('/')[-2][:3]):json.loads(z.read(n)) for n in z.namelist() if n.endswith('section.json')}
def seq(t):return np.array([A.index(c) for c in t if c in A],dtype=int)
def text(s):return ''.join(p['text'] for p in d[s]['pages'])
h=seq(text(15)).reshape(14,22); coords=[(5,c) for c in range(5,17)]+[(r,16) for r in range(6,9)]+[(8,c) for c in range(15,4,-1)]+[(r,5) for r in range(7,5,-1)]; v=np.array([h[r,c] for r,c in coords]);v=v[~np.isin(v,exc)];assert (len(v),v.sum(),gp[v].sum())==(27,464,1729)
t=text(9); R=seq(t); body=re.sub('<[^>]*>','',t); clauses=[seq(s) for s in body.split('.') if len(seq(s))]; print('ROOTS body clauses',len(clauses),'length',sum(map(len,clauses)),'heading length',len(R)-sum(map(len,clauses)));print('clause lengths', [len(c) for c in clauses]); print('clause GP sums',[int(gp[c].sum()) for c in clauses]); print('clause index sums',[int(c.sum()) for c in clauses]);
# decoded reference corpus from documented transforms
primes=np.array(list(primerange(2,10000))); log=np.ones((29,29)); reference=[]
for s in [0,1,2,3,4,5,6,16,17]:
 x=seq(text(s));
 for tr in d[s]['transformers']:
  name=tr['type']; skip=np.ones(len(x),bool);skip[tr.get('interrupt_indices',[])]=False
  if name=='AtbashTransformer':x=28-x
  elif name=='ShiftTransformer':x=(x+tr['shift'])%29
  elif name=='VigenereTransformer':x[skip]=(x[skip]-np.resize(seq(tr['key']),skip.sum()))%29
  elif name=='TotientPrimeTransformer':x[skip]=(x[skip]-(primes[:skip.sum()]-1))%29
  else:raise ValueError(name)
 reference.append(x); np.add.at(log,(x[:-1],x[1:]),1)
log=np.log(log/log.sum(1,keepdims=True)); score=lambda x:log[x[:-1],x[1:]].mean();print('reference fitted scores', [round(score(x),4) for x in reference]);print('roots raw',score(R))
# 48 cube orientations and reflections, no phase fitting. Each cube value supplies one constant key for one sentence, one block, or each 27th position.
orders=[]; cube=np.arange(27).reshape(3,3,3)
for p in itertools.permutations(range(3)):
 for f in itertools.product([1,-1],repeat=3):orders.append(cube.transpose(p)[::f[0],::f[1],::f[2]].ravel())
orders=np.array(orders);assert len(np.unique(orders,axis=0))==48
# 8 transformation families as functions of key index and text index. fixed from prior models.
cy=np.array([pow(27,i,29) for i in range(28)]);lg=np.zeros(29,int);lg[cy]=np.arange(28); inv=np.array([0]+[pow(i,-1,29) for i in range(1,29)])
F=np.array([(np.arange(29)[None,:]+s*k[:,None])%29 for k in [np.arange(29),gp%29,(gp-1)%29,lg] for s in [-1,1]]+[(np.arange(29)[None,:]*k[:,None])%29 for k in [np.arange(29),inv]]) # 10 x 29 key x 29 ciphertext
names=[f'{k} {s:+d}' for k in ['index','GP','totient','cycle'] for s in [-1,1]]+['multiply','divide']
# Score within groups only for block/sentence modes; precompute cost matrix of each block under each key.
modes={'sentences forward':clauses,'sentences backward':clauses[::-1], '64-block first removed':list(R[1:].reshape(27,64)), '64-block last removed':list(R[:-1].reshape(27,64)), '64-block middle removed':list(np.delete(R,864).reshape(27,64))}
# 27 streams from factorization 27x64: each position modulo 27. Score adjacent original positions for periodic keys separately below.
S=[]
for name,blocks in modes.items():
 c=np.stack([log[F[:,:,b[:-1]],F[:,:,b[1:]]].sum(-1) for b in blocks],axis=1) # model, block, key
 S.append(c/sum(len(b)-1 for b in blocks));print('raw mode',name, sum(log[b[:-1],b[1:]].sum() for b in blocks)/sum(len(b)-1 for b in blocks))
S=np.array(S)
def block_scores(keys):
 kk=keys[:,orders];return S[:,:,np.arange(27)[None,None,:],kk[None,None,:,:,:]].shape if False else np.stack([np.stack([ss[j,np.arange(27)[None,None,:],kk].sum(-1) for j in range(len(F))],axis=1) for ss in S],axis=1) # batch,mode,model,orientation
obs=block_scores(v[None])[0];print('best blocks by mode',[(name, names[np.unravel_index(obs[i].argmax(),obs[i].shape)[0]],int(np.unravel_index(obs[i].argmax(),obs[i].shape)[1]),float(obs[i].max())) for i,name in enumerate(modes)])
rng=np.random.default_rng(3301);N=10000; hits=np.zeros(len(modes)+1,int)
for _ in range(N//200):
 q=rng.permuted(np.tile(v,(200,1)),axis=1); ss=block_scores(q).max((2,3)); hits[:-1]+=(ss>=obs.max((1,2))).sum(0);hits[-1]+=(ss.max(1)>=obs.max()).sum()
print('block null tails',hits.tolist(),N)
# frozen natural 27 sentence partition versus prior equal-length split, compare direct GP and index checksum of sentence lengths with cube values.
l=np.array([len(b) for b in clauses]); G=np.array([gp[b].sum() for b in clauses]); I=np.array([b.sum() for b in clauses]);
def structure(q):
 x=q[:,orders]; w=gp[x]; return np.stack([ (l==w).sum(-1),(l%29==x).sum(-1),(G%29==x).sum(-1),(I%29==x).sum(-1)],-1).max(1)
o=structure(v[None])[0]; hit=np.zeros(4,int)
for _ in range(N//200):
 q=rng.permuted(np.tile(v,(200,1)),axis=1);hit+=(structure(q)>=o).sum(0)
print('sentence correspondence max length, length mod29, GP mod29,index mod29',o.tolist(),'null',hit.tolist(),N)
# Established p56 prime-totient mechanism, with each cube rune defining a start offset.
# Test sentence-wise restarts and 64-block restarts, with F either always skipped or never skipped.
P=(primes-1)%29; offsets=[np.arange(29),gp,lg]; labels=[]; mat=[]
for off,lab in zip(offsets,['index','GP','cycle']):
 for skip in [False,True]:
  for sign in [-1,1]:
   costs=[]
   for name,blocks in modes.items():
    C=[]
    for b in blocks:
     m=b!=0 if skip else np.ones(len(b),bool); k=np.zeros((29,len(b)),int); k[:,m]=P[off[:,None]+np.arange(m.sum())]; x=(b[None]+sign*k)%29; C.append(log[x[:,:-1],x[:,1:]].sum(1))
    costs.append(np.array(C)/sum(len(b)-1 for b in blocks))
   mat.append(costs);labels.append((lab,skip,sign))
S=np.array(mat).transpose(1,0,2,3); F=S[0] # reuse score function model count
obs=block_scores(v[None])[0];print('prime-restart best',[(name,labels[np.unravel_index(obs[i].argmax(),obs[i].shape)[0]],int(np.unravel_index(obs[i].argmax(),obs[i].shape)[1]),float(obs[i].max())) for i,name in enumerate(modes)])
N=10000; hits=np.zeros(len(modes)+1,int)
for _ in range(N//200):
 q=rng.permuted(np.tile(v,(200,1)),axis=1);ss=block_scores(q).max((2,3));hits[:-1]+=(ss>=obs.max((1,2))).sum(0);hits[-1]+=(ss.max(1)>=obs.max()).sum()
print('prime-restart null tails',hits.tolist(),N)
