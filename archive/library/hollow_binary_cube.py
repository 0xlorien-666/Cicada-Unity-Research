import numpy as np, sympy as s
exec(open('/mnt/data/hollow_audit.py').read().split('gp=np.array')[0])
a=np.array([A.index(c) for c in p54+p55 if c in A]);gp=np.array(list(s.primerange(2,110))); ids=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel();z=a[ids][::-1];cy=np.array([pow(27,i,29) for i in range(28)]);lg=np.full(29,-1);lg[cy]=np.arange(28);e=lg[z];rng=np.random.default_rng(128);N=20000
I=np.arange(128); masks=np.arange(1,128); ii=np.array([I[I<(I^m)] for m in masks]);jj=ii^masks[:,None]
names=['+1','-1','either','same orbit','same state','equal']
def stat(q):
 d=(q[:,ii]-q[:,jj])%28
 return np.stack([(d==1).sum(-1),(d==27).sum(-1),((d==1)|(d==27)).sum(-1),(d%7==0).sum(-1),(d%4==0).sum(-1),(d==0).sum(-1)],-1)
o=stat(e[None])[0]; ns=[]
for _ in range(N//100):
 q=np.tile(e,(100,1));q[:,7:]=rng.permuted(q[:,7:],axis=1);ns.append(stat(q))
ns=np.concatenate(ns);mu=ns[:4000].mean(0);sd=ns[:4000].std(0);zs=(o-mu)/np.maximum(sd,1e-9); zz=(ns[4000:]-mu)/np.maximum(sd,1e-9)
for j in np.argsort(zs.ravel())[-10:][::-1]:
 r,c=np.unravel_index(j,zs.shape);print('xor',r+1,format(r+1,'07b'),names[c],o[r,c],round(zs[r,c],3),'tail',(ns[4000:,r,c]>=o[r,c]).sum())
print('global',int((zz.max((1,2))>=zs.max()).sum()),16000)
print('axes',[(int(m),o[m-1].tolist()) for m in [1,2,4,8,16,32,64]])
H=np.array([[(-1)**((int(i)&int(j)).bit_count()) for j in I] for i in I],dtype=np.int16)
def signals(q):
 v=cy[q];g=q%7;t=q%4
 return np.stack([v,gp[v],q,g,t,*[(v>>i)&1 for i in range(5)],*[(q>>i)&1 for i in range(5)]],axis=1)
signames=['index','GP','cycle','group','state']+[f'index bit {i}' for i in range(5)]+[f'cycle bit {i}' for i in range(5)]
def wal(q):
 v=signals(q).astype(float);v-=v.mean(-1,keepdims=True);return np.abs(v@H[:,1:])/np.maximum(np.sqrt((v*v).sum(-1,keepdims=True)),1e-9)
w=wal(e[None])[0];cnt=0;cntfixed=0; n=10000; best=np.unravel_index(w.argmax(),w.shape)
for _ in range(n//200):
 q=np.tile(e,(200,1));q[:,7:]=rng.permuted(q[:,7:],axis=1);ww=wal(q);cnt+=(ww.max((1,2))>=w.max()-1e-10).sum();cntfixed+=(ww[:,best[0],best[1]]>=w.max()-1e-10).sum()
print('Walsh best',signames[best[0]],best[1]+1,format(best[1]+1,'07b'),w.max(),'global',cnt,n,'local',cntfixed)
def rank(v):
 b=[int(x) for x in v];r=0
 for k in range(6,-1,-1):
  ix=next((i for i in range(r,len(b)) if b[i]>>k&1),None)
  if ix is None:continue
  b[r],b[ix]=b[ix],b[r]
  for i in range(len(b)):
   if i!=r and b[i]>>k&1:b[i]^=b[r]
  r+=1
 return r
for name,v in [('index',z[:7]),('GP',gp[z[:7]]),('cycle',e[:7])]:
 print('prefix',name,v,'rank',rank(v),'forward/inverse',o[v-1,:2].tolist(),'xor all',np.bitwise_xor.reduce(v))
