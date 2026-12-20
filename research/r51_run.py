from pathlib import Path
import sys,re,json,math,hashlib,collections
import numpy as np
raw=Path(sys.argv[1]).read_bytes();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
S=[np.array([[int(x) for x in line.split()] for line in p.strip().splitlines()]) for p in re.split(r'\r?\n\s*\r?\n',raw.decode().strip())];I,M,W=S
assert [s.shape for s in S]==[(5,5),(7,7),(5,5)]
pr=[i for i in range(2,10001) if all(i%d for d in range(2,math.isqrt(i)+1))]
r=pr.index(3301)+1
fib=[0,1]
for _ in range(15):fib.append(fib[-1]+fib[-2])
grid=[i+1 for i in fib[:2]+fib[3:16+1]]
# previous p15 grid: first sixteen distinct F indexed ranks
assert grid==[1,2,3,4,6,9,14,22,35,56,90,145,234,378,611,988],grid
nums=[abs(3301-pr[n-1]) for n in grid];print('p15 rank grid',grid,'gaps',nums)
hits=[]
for y in range(-2,3):
 for x in range(-2,3):
  a,b,c=int(I[y+2,x+2]),int(M[y+3,x+3]),int(W[y+2,x+2])
  n=r-c+1
  if a==280 and b==72: print('centered matching title pair',(y,x),'values',a,b,c,'third rank',n,'prime',pr[n-1],'p15 gap',3301-pr[n-1])
  if n in grid:hits.append(((y,x),c,n,a,b))
print('Wisdom rank hits',hits)
# fixed orientation conditional on I location; central orbit never eligible
print('fixed title 72 occurrences',np.argwhere(M==72).tolist(),'280 occurrences',np.argwhere(I==280).tolist())
print('source third noncentral aligned orbit count',12,'hit orbits',len(hits)//2)
print('intervals',[(r-g+1,r,g) for g in [280,320]])
# genuine matrix action
A=M%29;E=np.eye(7,dtype=int);J=E[:,::-1]
P=[E]
for k in range(1,281):P.append(P[-1]@A%29)
assert np.array_equal(P[-1],E)
order=next(k for k in range(1,281) if np.array_equal(P[k],E));assert order==280
def rank(a):
 a=np.array(a,dtype=int)%29;i=0
 for j in range(a.shape[1]):
  v=next((k for k in range(i,a.shape[0]) if a[k,j]),None)
  if v is None:continue
  a[[i,v]]=a[[v,i]];a[i]=a[i]*pow(int(a[i,j]),-1,29)%29
  for k in range(a.shape[0]):
   if k!=i:a[k]=(a[k]-a[k,j]*a[i])%29
  i+=1
 return i
print('audio order',order,'M7 order',next(k for k in range(1,41) if np.array_equal(P[(7*k)%280],E)))
print('M140 rank +/-',rank(P[140]+E),rank(P[140]-E),'reversal powers',[k for k in range(280) if np.array_equal(P[k],J)])
print('M140 equals negative J',np.array_equal(P[140],-J%29),'M140 commutes J',np.array_equal(P[140]@J%29,J@P[140]%29))
print('M140 matrix',P[140].tolist())
print('projectors rank symmetric/antisymmetric involution-negative',rank((P[140]-E)@(E+J)),rank((P[140]-E)@(E-J)))
# source text and training known sections
R='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
K=json.loads(Path(sys.argv[2]).read_text());U=json.loads(Path(sys.argv[3]).read_text());assert U['010_mobius']['sha']=='7f1c54d7b55f7f7043a250f86f3225d7cf571b1a'
seq=lambda txt:np.array([R.index(c) for c in txt if c in R],int)
rawseq=lambda d:seq(''.join(p['text'] for p in d['pages']))
D=[]
for name,v in K.items():
 d=v['data'];x=rawseq(d)
 for tr in d['transformers']:
  mask=np.ones(len(x),bool);mask[tr.get('interrupt_indices',[])]=False;k=tr['type']
  if k=='AtbashTransformer':x=28-x
  elif k=='ShiftTransformer':x=(x+tr['shift'])%29
  elif k=='VigenereTransformer':x[mask]=(x[mask]-np.resize(seq(tr['key']),mask.sum()))%29
  elif k=='TotientPrimeTransformer':x[mask]=(x[mask]-np.array(pr[:mask.sum()])+1)%29
  else:raise ValueError(k)
 D.append(x)
assert [len(y) for y in D]==[184,515,157,778,755,319,89,85,95]
L=np.ones((29,29))
for y in D[:7]:np.add.at(L,(y[:-1],y[1:]),1)
L=np.log(L/L.sum(axis=1,keepdims=True))
score=lambda v:L[v[:-1],v[1:]].mean()
x=rawseq(U['010_mobius']['data'])[9:];assert len(x)==1894
b=x[184:464];z=x[144:464];assert np.array_equal(z.reshape(8,40)[1:].ravel(),b)
hp=np.array(P[:-1])
def apply(b,g,s,dynamic=True):
 v=b.reshape(40,7) if g==0 else b.reshape(7,40).T
 e=(s*7*np.arange(40))%280 if dynamic else np.full(40,s%280)
 out=np.einsum('nij,nj->ni',hp[e],v)%29
 return out.ravel() if g==0 else out.T.ravel()
print('score raw',score(b),'known p56/p57',[score(v) for v in D[-2:]],'rank block length',len(b),'F',sum(b==0))
plant=D[1][:280];print('plant source score',score(plant))
for g in range(2):
 print('plant',g,'encoded',score(apply(plant,g,1)),'exact inverse',np.array_equal(apply(apply(plant,g,1),g,-1),plant))
 for s in [-1,1]:
  y=apply(b,g,s);print('geom',g,'sign',s,'dynamic',score(y),'halves',[score(y[:140]),score(y[140:])],'static',score(apply(b,g,s,False)))
def gains(a):return np.array([score(apply(a,g,s))-score(a) for g in range(2) for s in [-1,1]])
obs=gains(b);null=np.array([gains(np.roll(b,k)) for k in range(280)])
mu=null.mean(axis=0);sd=null.std(axis=0);q=(obs-mu)/sd;Z=(null-mu)/sd
print('clock gains',obs.tolist(),'null mean',mu.tolist(),'tails',(null>=obs).mean(axis=0).tolist(),'family max z tail',float((Z.max(axis=1)>=q.max()).mean()))
