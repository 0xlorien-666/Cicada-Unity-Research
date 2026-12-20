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
for i,k in [(-2,'016_an_end'),(-1,'017_parable')]:
 sp=spans(K[k]['data']);G=gather(sp,len(D[i]));print('known',k,'words',len(sp),'score',float(wscore(D[i],G)),'lex>=3',len(lex(D[i],sp)),flush=True)
x=raw(K['016_an_end']['data']);sp=spans(K['016_an_end']['data']);best,info=search(x,(P[:len(x)]-1)%29,sp,False,True);print('p56 word calibration matches',int((info[3]==D[-2]).sum()),flush=True)
d=U['010_mobius']['data'];x=raw(d)[9:][184:464];start=9+184;end=9+464
sp=[(a-start,b-start) for a,b in spans(d) if a>=start and b<=end];G=gather(sp,len(x));keys=(P[184:464]-1)%29
f,m,t=masks(x);y=(x-keys[t[1123]]*m[1123])%29
print('actual full words',len(sp),'covered',sum(b-a for a,b in sp),'raw word score',float(wscore(x,G)),'fixed prior mask score',float(wscore(y,G)),'frozen lex>=3',len(lex(y,sp)),flush=True)
best,info=search(x,keys,sp,True,True);print('best word score',best,'params',info[:3],'lex positions',lex(info[3],sp),'agree prior',int((y==info[3]).sum()),flush=True)
rng=np.random.default_rng(3301);null=[]
for rot in rng.choice(np.arange(1,len(x)),size=99,replace=False):
 z,v=search(np.roll(x,int(rot)),keys,sp,True,False);null.append(z)
print('null mean',float(np.mean(null)),'max',float(max(null)),'conditional tail',(1+sum(v>=best for v in null))/100,flush=True)
