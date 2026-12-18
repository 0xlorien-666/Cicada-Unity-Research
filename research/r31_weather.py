"""R31. Pass the path to the pinned cicada_tools checkout. Only JSON is read."""
from pathlib import Path
import hashlib,sys,json,re
import numpy as np
root=Path(sys.argv[1])/"liber_primus"
D={str(i):json.loads(next(root.glob(f"{i:03d}_*/section.json")).read_text(encoding="utf-8")) for i in [0,1,2,3,4,5,6,7,16,17]}
assert hashlib.sha256(json.dumps(D,sort_keys=True).encode()).hexdigest()=="eb1efad0417756536a0fd3a67974e9cb692f383606ac5388d27e5f2818f32da4"
ab='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'
abc='F U TH O R C G W H N I J EO P X S T B E M L NG OE D A AE Y IA EA'.split()
raw=''.join(p['text'] for p in D['7']['pages'][:3])
x=np.array([ab.index(c) for c in raw if c in ab])
assert len(x)==729
read=lambda a:' '.join(abc[i] for i in a)
starts=[349,365,370,377,393,400,416]
keys=[[25,10,28],[14,14,10],[8,21,5],[8,21,2],[10,14,11],[5,5,1],[19,5,5]]
import math,itertools

def arr(t):return np.array([ab.index(c)for c in t if c in ab])
sol={}
for n in [0,1,2,3,4,5,6,16,17]:
 sec=D[str(n)]; a=arr(''.join(p['text']for p in sec['pages']))
 for f in sec['transformers']:
  if f['type']=='AtbashTransformer':a=28-a
  elif f['type']=='ShiftTransformer':a=(a+3)%29
  else:
   mask=~np.isin(np.arange(len(a)),f['interrupt_indices'])
   key=arr(f['key']) if 'key' in f else np.array([i-1 for i in range(2,1500) if all(i%j for j in range(2,math.isqrt(i)+1))])
   a[mask]=(a[mask]-np.resize(key,mask.sum()))%29
 sol[n]=a
ct=sum(np.bincount(a[:-1]*29+a[1:],minlength=841).reshape(29,29) for k,a in sol.items() if k<7)
f=(ct.sum(0)+1)/(ct.sum()+29);log=np.log((ct+8*f)/(ct.sum(1)[:,None]+8))
def score(y):return log[y[...,:-1],y[...,1:]].mean(-1)
rng=np.random.default_rng(3301)
known=np.concatenate([np.lib.stride_tricks.sliding_window_view(sol[i],12)for i in [16,17]])
def report(y):
 print(read(y),round(score(y),3),'solved percentile',round(100*np.mean(score(known)<=score(y)),2))
print('bench',np.quantile(score(known),[.05,.5,.95]),read(sol[16][:10]),read(sol[17][:10]))

# Continue the final key by cycling its columns.
routes=[];K=[]
for jumps in [(7,16),(16,7)]:
 pos=415+np.cumsum(jumps*2)
 for dirs in itertools.product([1,-27],repeat=4):
  q=(pos[:,None]+np.array(dirs)[:,None]*np.arange(3)).flatten()
  for rot in [1,-1,0]:
   routes.append(q);K.append(np.concatenate([np.roll(keys[-1],rot*j)for j in range(1,5)]))
routes=np.array(routes);K=np.array(K)
Y=(x[routes]-K)%29
print('first',routes[0]+1);report(Y[0])
j=score(Y).argmax();print('best',j,routes[j]+1);report(Y[j])
z=np.array([score((rng.permutation(x)[routes]-K)%29).max()for i in range(5000)])
print('shuffled',sum(z>=score(Y[j])))

# Transfer the fitted formula without refitting on the two other pairs.
def feoh(r):
 l=x[r-1];p=x[r+13];s=x[r+15];d=p-l;h=(p+s)*15%29
 return np.array([[x[r-11],l+x[r+1],x[r-9]],[h,h,l+x[r+1]],[d,-d,l],[d,-d,s-p]])%29
for r in [345,486,618]:
 a=feoh(r);y=np.concatenate([(x[r+j+t*np.arange(n)]-np.resize(k,n))%29 for k,j,t,n in zip(a,[3,19,24,31],[1,1,-27,1],[7,5,5,4])])
 print(r+1,read(y),score(y))

# Retrospective route and the next four runes for each key.
used=[]
for a,k,n,d in zip(starts,keys,[7,5,5,4,4,3,3],[1,1,-27,1,1,1,-27]):
 q=a+d*np.arange(n+4);used.extend(q[:n])
 y=(x[q-1]-np.resize(k,n+4))%29
 print(q[:n],read(y[:n]),'then',read(y[n:]))
print(len(used),len(set(used)),sum(349<=i<=416 for i in set(used)))

# Fit the affine map on four transitions.
def solve(a,b):
 a=np.column_stack((a,b))%29
 for i in range(len(a)):
  u=np.flatnonzero(a[i:,i])
  if not len(u):return None
  j=u[0]+i;a[[i,j]]=a[[j,i]]
  a[i]=a[i]*pow(int(a[i,i]),-1,29)%29
  f=a[:,i].copy();f[i]=0;a=(a-f[:,None]*a[i])%29
 return a[:,len(a):]
A=np.c_[keys,np.ones(7,int)];B=np.c_[keys[1:],np.diff(starts)]
for i in range(3):
 m=solve(A[i:i+4],B[i:i+4])
 print(i,None if m is None else (A@m%29).tolist())
print(B)

# Compare fixed-gap and flexible-gap searches on the same permutations.
rng=np.random.default_rng(3301)
steps=np.array([1,-1,3,-3,9,-9,14,-14,27,-27,81,-81,26,-26,28,-28])
a,s=np.meshgrid(np.arange(729),steps);ok=(a+4*s>=0)&(a+4*s<729);a=a[ok];s=s[ok]
def run(b):
 # vectorized by prefiltering only first and fourth
 h,j=np.where((b[:,a]-b[:,a+3*s])%29==7)
 i=((b[h,a[j]+s[j]]-b[h,a[j]+4*s[j]])%29==15)
 h=h[i];v=a[j[i]];d=s[j[i]]
 l,m=np.where(((b[h,v,None]-b[h[:,None],(v[:,None]+np.arange(1,29))%729])%29==11)&(v[:,None]+np.arange(1,29)<729))
 w=v[l]+m+1;q=w[:,None]+3*steps
 hits=(q>=0)&(q<729)&((b[h[l,None],q%729]-b[h[l],w,None])%29==18)&((b[h[l,None],(w[:,None]+steps)%729]-b[h[l],v[l]+d[l],None])%29==2)
 f,t=np.where(hits)
 if len(b)==1:print([(int(v[l[i]]+1),int(d[l[i]]),int(w[i]+1),int(steps[k]))for i,k in zip(f,t)])
 return np.array([len(np.unique(h[l[f]][m[f]==6])),len(np.unique(h[l[f]]))])
print(run(x[None]))
print(sum(run(rng.permuted(np.broadcast_to(x,(100,729)),axis=1)) for _ in range(50)))
