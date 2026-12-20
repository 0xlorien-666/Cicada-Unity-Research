import math,sys,json,hashlib
from pathlib import Path
from itertools import product
import numpy as np
A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
P=np.array([i for i in range(2,20000) if all(i%d for d in range(2,math.isqrt(i)+1))])
K=json.loads(Path(sys.argv[1]).read_text());U=json.loads(Path(sys.argv[2]).read_text())
assert U['010_mobius']['sha']=='7f1c54d7b55f7f7043a250f86f3225d7cf571b1a'
assert K['016_an_end']['sha']=='0a4ce6b2688360ca6b6a58a47488edf13987963f'
seq=lambda txt:np.array([A.index(c) for c in txt if c in A],dtype=np.int16)
raw=lambda d:seq(''.join(p['text'] for p in d['pages']))
D=[]
for k,v in K.items():
 d=v['data'];x=raw(d)
 for tr in d['transformers']:
  m=np.ones(len(x),bool);m[tr.get('interrupt_indices',[])]=False;t=tr['type']
  if t=='AtbashTransformer':x=28-x
  elif t=='ShiftTransformer':x=(x+tr['shift'])%29
  elif t=='VigenereTransformer':x[m]=(x[m]-np.resize(seq(tr['key']),m.sum()))%29
  elif t=='TotientPrimeTransformer':x[m]=(x[m]-P[:m.sum()]+1)%29
  else:raise ValueError(t)
 D.append(x)
assert [len(y) for y in D]==[184,515,157,778,755,319,89,85,95]
uni=np.ones(29);bi=np.zeros((29,29));tri=np.zeros((29,29,29))
reference=json.loads(Path(sys.argv[3]).read_text())
for name,v in reference.items():
 b=v['content'].encode()
 assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==v['sha']
train=[seq(v['content']) for k,v in reference.items() if '_p56_' not in k and '_p57_' not in k]
assert sum(map(len,train))==2799
assert np.array_equal(seq(reference['pages/solved_p56_an_end.txt']['content']),D[-2])
for x in train:
 np.add.at(uni,x,1);np.add.at(bi,(x[:-1],x[1:]),1);np.add.at(tri,(x[:-2],x[1:-1],x[2:]),1)
uni/=uni.sum();bi=(bi+8*uni)/(bi.sum(axis=1,keepdims=True)+8);tri=(tri+8*bi[None,:,:])/(tri.sum(axis=2,keepdims=True)+8);L=np.log(tri)
def score(x):return L[x[..., :-2],x[...,1:-1],x[...,2:]].mean(axis=-1)
def masks(x):
 f=np.flatnonzero(x==0);N=1<<len(f);assert N<=65536
 m=np.ones((N,len(x)),dtype=bool)
 for j,k in enumerate(f):m[:,k]=((np.arange(N)>>j)&1)==0
 t=(np.cumsum(m,axis=1,dtype=np.int16)-1).clip(0)
 return f,m,t
def evaluate(x,keys,all_ops=True,detail=False):
 f,m,t=masks(x);best=-1e9;bestinfo=None;primary=None
 for direction,sign in ([(1,-1),(1,1),(-1,-1),(-1,1)] if all_ops else [(1,-1)]):
  k=keys if direction==1 else keys[::-1];y=(x[None,:]+sign*k[t]*m)%29
  scores=score(y);i=int(scores.argmax())
  if direction==1 and sign==-1:primary=float(scores[0])
  if detail:print('operator',direction,sign,'no_skip',float(scores[0]),'best',float(scores[i]),'mask',i,'skip',f[~m[i,f]].tolist(),'best_half',[float(score(y[i,:len(x)//2])),float(score(y[i,len(x)//2:]))],flush=True)
  if scores[i]>best:best=float(scores[i]);bestinfo=(direction,sign,i,y[i].copy())
 return best,bestinfo,primary

import re
B=29
uni=np.ones(30);bi=np.zeros((30,30));tri=np.zeros((30,30,30));dictionary=set()
for name,v in reference.items():
 if '_p56_' in name or '_p57_' in name:continue
 for w in re.findall('['+A+']+',v['content']):
  q=tuple(map(A.index,w));dictionary.add(q)
  z=np.array([B,B,*q,B])
  np.add.at(uni,z,1);np.add.at(bi,(z[:-1],z[1:]),1);np.add.at(tri,(z[:-2],z[1:-1],z[2:]),1)
uni/=uni.sum();bi=(bi+8*uni)/(bi.sum(axis=1,keepdims=True)+8);tri=(tri+8*bi[None,:,:])/(tri.sum(axis=2,keepdims=True)+8);W=np.log(tri)
def spans(d):
 pos=0;start=None;out=[]
 for page in d['pages']:
  for c in page['text']:
   if c in A:
    if start is None:start=pos
    pos+=1
   elif c in '-.':
    if start is not None:out.append((start,pos));start=None
 if start is not None:out.append((start,pos))
 return out
def gather(sp,n):
 chains=[]
 for a,b in sp:
  chains.extend(np.array([n,n,*range(a,b),n])[i:i+3].tolist() for i in range(b-a+1))
 return np.array(chains)
def wscore(y,G):
 y=np.concatenate((y,np.full(y.shape[:-1]+(1,),29,dtype=np.int16)),axis=-1)
 return W[y[...,G[:,0]],y[...,G[:,1]],y[...,G[:,2]]].mean(axis=-1)
def lex(y,sp):
 return [(a,b) for a,b in sp if b-a>=3 and tuple(y[a:b]) in dictionary]
def search(x,keys,sp,ops=True,detail=False):
 f,m,t=masks(x);G=gather(sp,len(x));best=(-1e9,None)
 for di,sign in ([(1,-1),(1,1),(-1,-1),(-1,1)] if ops else [(1,-1)]):
  k=keys if di==1 else keys[::-1];y=(x[None,:]+sign*k[t]*m)%29
  z=wscore(y,G);i=int(z.argmax())
  if detail:print('op',di,sign,'none',float(z[0]),'best',float(z[i]),'mask',i,'lex matches',len(lex(y[i],sp)),flush=True)
  if float(z[i])>best[0]:best=(float(z[i]),(di,sign,i,y[i].copy()))
 return best

# W is word-aware score, L original rune trigram. Source matrix hash
rawsquare=Path(sys.argv[4]).read_bytes()
assert hashlib.sha1(f'blob {len(rawsquare)}\0'.encode()+rawsquare).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
S=[np.array([[int(x) for x in line.split()] for line in p.strip().splitlines()]) for p in re.split(r'\r?\n\s*\r?\n',rawsquare.decode().strip())]
M=S[1]%29;E=np.eye(7,dtype=np.int64);powers=[E]
for i in range(1,281):powers.append(powers[-1]@M%29)
assert np.array_equal(powers[-1],E) and not any(np.array_equal(p,E) for p in powers[1:-1])
H=np.array(powers[:-1],dtype=np.int16)
d=U['010_mobius']['data'];x=raw(d)[9:][184:464];start=9+184;end=9+464
sp=[(a-start,b-start) for a,b in spans(d) if a>=start and b<=end];G=gather(sp,len(x))
key=(P[184:464]-1)%29;f,m,t=masks(x);fixed=key[t[1123]]*m[1123]
assert len(x)==280
def transform(v,g,s):
 a=v.reshape(40,7) if g==0 else v.reshape(7,40).T
 out=np.einsum('nij,nj->ni',H[(s*7*np.arange(40))%280],a)%29
 return out.ravel() if g==0 else out.T.ravel()
def fixed_models(v):
 result=[]
 for mi,k in enumerate([key,fixed]):
  for order in [0,1]:
   for g in [0,1]:
    for s in [-1,1]:
     y=transform((v-k)%29,g,s) if order==0 else (transform(v,g,s)-k)%29
     result.append(((mi,order,g,s),y))
 return result
for par,y in fixed_models(x):pass
print('source rank',int(P[184]),int(P[463]),'matrix order',280,'fixed models',16,flush=True)
# synthetic invert every fixed model
plant=D[1][:280]
for (mi,order,g,s),out in fixed_models(x):
 k=[key,fixed][mi]
 enc=(transform(plant,g,-s)+k)%29 if order==0 else transform((plant+k)%29,g,-s)
 dec=transform((enc-k)%29,g,s) if order==0 else (transform(enc,g,s)-k)%29
 assert np.array_equal(plant,dec)
print('fixed plants exact 16/16',flush=True)
metrics=lambda v:np.array([float(score(v)),float(wscore(v,G))])
obs=np.array([metrics(v) for p,v in fixed_models(x)])
for (p,y),q in zip(fixed_models(x),obs):print('fixed',p,*q.tolist(),'lex',len(lex(y,sp)),flush=True)
null=np.array([np.array([metrics(y) for p,y in fixed_models(np.roll(x,j))]).max(axis=0) for j in range(1,280)])
print('fixed max',obs.max(axis=0).tolist(),'null mean',null.mean(axis=0).tolist(),'conditional tails',((1+(null>=obs.max(axis=0)).sum(axis=0))/280).tolist(),flush=True)
# compute exact Viterbi over 280 independently chosen matrix exponents per contiguous vector
def candidates(v,k,order):
 v=v.reshape(-1,7);k=k.reshape(-1,7)
 return np.einsum('eij,bj->bei',H,(v-k)%29)%29 if order==0 else (np.einsum('eij,bj->bei',H,v)-k[:,None,:])%29
def optimum(C,check=False):
 B,N,_=C.shape
 within=L[C[:,:,:-2],C[:,:,1:-1],C[:,:,2:]].sum(axis=2)
 val=within[0].copy();backs=[]
 for j in range(1,B):
  prev=C[j-1];cur=C[j]
  trans=L[prev[:,5,None],prev[:,6,None],cur[None,:,0]]+L[prev[:,6,None],cur[None,:,0],cur[None,:,1]]
  total=val[:,None]+trans
  ix=total.argmax(axis=0);val=total[ix,np.arange(N)]+within[j];backs.append(ix)
 z=int(val.argmax());path=[z]
 for back in backs[::-1]:z=int(back[z]);path.append(z)
 path=path[::-1];y=C[np.arange(B),path].ravel();result=float(val.max()/(7*B-2))
 assert abs(result-float(score(y)))<1e-10
 if check:
  assert B==2
  exact=np.max(within[0,:,None]+within[1,None,:]+L[C[0,:,5,None],C[0,:,6,None],C[1,None,:,0]]+L[C[0,:,6,None],C[1,None,:,0],C[1,None,:,1]])/(7*B-2)
  assert abs(exact-result)<1e-12
 return result,y,path
optimum(candidates(x[:14],key[:14],0),True);print('DP exhaustive 2-block control exact',flush=True)
rng=np.random.default_rng(3301)
for i,p in enumerate(D[-2:]):
 n=len(p)//7*7;p=p[:n];k=key[:n];e=rng.integers(0,280,n//7)
 for order in [0,1]:
  # encryption inverse: before prime addition or after prime addition
  enc=(np.einsum('bij,bj->bi',H[e],p.reshape(-1,7)).ravel()+k)%29 if order==0 else np.einsum('bij,bj->bi',H[e],(p+k).reshape(-1,7)).ravel()%29
  c=candidates(enc,k,order);assert np.array_equal(c[np.arange(len(e)),(-e)%280].ravel(),p)
  v,y,path=optimum(c)
  print('independent known plant',i,order,'length',n,'true',float(score(p)),'max',v,'matches',int((p==y).sum()),flush=True)
known=np.array([float(score(v[i:i+280])) for v in train for i in range(len(v)-279)])
print('LP1 280 window trigram scores min/median/max',np.quantile(known,[0,.5,1]).tolist(),'n',len(known),flush=True)
def arbit(v,verbose=False):
 results=[]
 for mi,k in enumerate([key,fixed]):
  for o in [0,1]:
   q,y,p=optimum(candidates(v,k,o));results.append((q,float(wscore(y,G))))
   if verbose:print('arbitrary',mi,o,'score',q,'word score',float(wscore(y,G)),'lex',len(lex(y,sp)),'distinct powers',len(set(p)),'first 7 indices',y[:7].tolist(),flush=True)
 return np.array(results)
v=arbit(x,True)
null=np.array([arbit(np.roll(x,int(j))).max(axis=0) for j in rng.choice(np.arange(1,280),39,replace=False)])
print('arbitrary max',v.max(axis=0).tolist(),'conditional rotation mean',null.mean(axis=0).tolist(),'max',null.max(axis=0).tolist(),'tail',((1+(null>=v.max(axis=0)).sum(axis=0))/40).tolist(),flush=True)
