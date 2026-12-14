import numpy as np
from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
G=gp%29
U=np.ones(29); B=np.ones((29,29)); T=np.zeros((29,29,29))
for s in [0,2,3,5,6]:
 x=decode(s);np.add.at(U,x,1);np.add.at(B,(x[:-1],x[1:]),1);np.add.at(T,(x[:-2],x[1:-1],x[2:]),1)
U=np.log(U/U.sum());B=B/B.sum(1,keepdims=True);T=np.log((T+8*B[None,:,:])/(T.sum(2,keepdims=True)+8));B=np.log(B)
pairs=[np.argwhere((G[None,:]-G[:,None])%29==k) for k in range(29)]
cache={}
for rev in [0,1]:
 for i,p in enumerate(pairs):
  a,b=p[:,rev],p[:,1-rev]
  for j,q in enumerate(pairs):
   c,d=q[:,rev],q[:,1-rev]
   cache[rev,i,j]=T[a[:,None],b[:,None],c[None,:]]+T[b[:,None],c[None,:],d[None,:]]
def viterbi(z,rev=0,trace=False):
 p=pairs[z[0]];a,b=p[:,rev],p[:,1-rev];v=U[a]+B[a,b];backs=[]
 for i,j in zip(z[:-1],z[1:]):
  w=v[:,None]+cache[rev,i,j]
  if trace:backs.append(w.argmax(0))
  v=w.max(0)
 if not trace:return float(v.max())
 ix=[int(v.argmax())]
 for bp in backs[::-1]:ix.append(int(bp[ix[-1]]))
 out=np.array([pairs[k][a] for k,a in zip(z,ix[::-1])]);return float(v.max()),out[:,::1 if not rev else -1].ravel()
def score(z):return max(viterbi(z[::dr],r) for dr in [1,-1] for r in [0,1])/(2*len(z))
rng=np.random.default_rng(61210);h=seq(text(15));d=np.r_[0,np.diff(h)%29];centers=[61,111,161,211,261]
Zs=np.array([(d[c+np.arange(1,25)]-d[c-np.arange(1,25)]-12)%29 for c in centers]);actual=np.array([score(z) for z in Zs]);print('pair min/max',min(map(len,pairs)),max(map(len,pairs)));print('actual frame scores',actual)
N=1000;null=np.array([[score(rng.permutation(z)) for z in Zs] for _ in range(N)])
print('null means',null.mean(0),'individual tails',(null>=actual).sum(0),'combined tail',sum(null.mean(1)>=actual.mean()),N,'actual mean',actual.mean());threshold=np.quantile(null.ravel(),.95);print('pooled null 95th',threshold)
held=[decode(i) for i in [1,4,16,17]]
for fidelity in [1,.95,.9,.8,0]:
 sc=[];acc=[];hit=[];top=[]
 for k in range(120):
  t=held[k%len(held)];p=t[rng.integers(0,len(t)-47):][:48];z=(G[p[1::2]]-G[p[::2]])%29;bad=rng.random(24)>=fidelity;z[bad]=rng.integers(0,29,bad.sum());v,q=viterbi(z,trace=True);sc.append(v/48);acc.append(np.mean(p==q));hit.append(np.array_equal(p,q));top.append(score(z))
 print('planted fidelity',fidelity,'mean score',np.mean(sc),'mean best score',np.mean(top),'letter accuracy',np.mean(acc),'exact recovered',sum(hit),'of',len(hit),'detected',sum(np.array(top)>threshold))
