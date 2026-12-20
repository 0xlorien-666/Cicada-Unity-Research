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

def folds(x,keys,ops=True):
 f,m,t=masks(x);n=len(x);N=len(m)
 g=np.arange(n-2)//7;inside=(np.arange(n-2)%7)<=4
 is0=inside&(g%2==0);is1=inside&(g%2==1)
 best=[(-1e9,None),(-1e9,None)];full=-1e9
 for dir,sign in ([(1,-1),(1,1),(-1,-1),(-1,1)] if ops else [(1,-1)]):
  k=keys if dir==1 else keys[::-1];y=(x[None,:]+sign*k[t]*m)%29
  z=L[y[:,:-2],y[:,1:-1],y[:,2:]]
  p0=z[:,is0].mean(axis=1);p1=z[:,is1].mean(axis=1)
  full=max(full,float(z.mean(axis=1).max()))
  for j,(train,test) in enumerate(((p0,p1),(p1,p0))):
   i=int(train.argmax())
   if float(train[i])>best[j][0]:best[j]=(float(train[i]),(float(test[i]),dir,sign,i,y[i].copy()))
 return full,best
def out(q):
 return [(float(a),b[0],b[1:4]) for a,b in q]
x=raw(K['016_an_end']['data']);full,b=folds(x,(P[:len(x)]-1)%29,False)
print('p56 split calibration',out(b),'matches',[int((v[1][-1]==D[-2]).sum()) for v in b],flush=True)
x=raw(U['010_mobius']['data'])[9:][184:464];keys=(P[184:464]-1)%29
full,b=folds(x,keys);hold=np.mean([v[1][0] for v in b]);print('actual',full,'split fits',out(b),'mean heldout',hold,'crossfit equal indices',int((b[0][1][-1]==b[1][1][-1]).sum()),flush=True)
stats=[]
for k in range(1,280):
 a,v=folds(np.roll(x,k),keys);stats.append((a,np.mean([s[1][0] for s in v])))
 if k%70==0:print('rotations complete',k,flush=True)
z=np.array(stats);obs=np.array([full,hold])
print('all rotations means',z.mean(axis=0).tolist(),'max',z.max(axis=0).tolist(),'rank incl actual',(1+(z>=obs).sum(axis=0)).tolist(),'tail',((1+(z>=obs).sum(axis=0))/280).tolist(),flush=True)
