from pathlib import Path
import numpy as np
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
# Marginal likelihood for two interleaved centre-out reading orders, vs independent letters.
counts=np.ones((29,29)); freq=np.ones(29)
for s in range(5):
 x=decode(s);np.add.at(counts,(x[:-1],x[1:]),1);np.add.at(freq,x,1)
B=counts/counts.sum(1,keepdims=True); p=freq/freq.sum(); G=gp%29
mask=np.array([(G[None,:]-G[:,None])%29==v for v in range(29)],float)
fidelities=[.6,.8,1.0];kernels=[]
for f in fidelities:
 E=f*mask+(1-f)/29; K=B[None,:,:]@(B[None,:,:]*E)
 init=np.einsum('a,zab->zb',p,B[None,:,:]*E); iid=np.einsum('a,b,zab->z',p,p,E);kernels.append((K,init,iid))
def calc(z,models=range(6)):
 n,r,w=z.shape;out=[]
 for m in models:
  K,init,iid=kernels[m//2]; a=((-1 if m%2 else 1)*z%29).reshape(-1,w);v=init[a[:,0]].copy();vs=v.sum(1);log=np.log(vs);v/=vs[:,None]
  for i in range(1,w):
   v=np.einsum('bi,bij->bj',v,K[a[:,i]]);vs=v.sum(1);log+=np.log(vs);v/=vs[:,None]
  log-=np.log(iid[a]).sum(1);out.append(log.reshape(n,r).sum(1))
 return np.array(out).T
rng=np.random.default_rng(331201);N=1000
units=[('U54',seq(text(15)),61,50,24,12,False),('U06',seq(text(8))[812:1145],38,80,28,12,True),('U33B',seq(text(13))[91:1559],79,80,28,15,True)]
held=[decode(i) for i in [5,6,16,17]]
for name,x,start,period,w,shift,half in units:
 d=np.r_[0,np.diff(x)%29];k=np.arange(w) if half else np.arange(1,w+1);frames=[]
 for c in range(start,len(d),period):
  l=c-k-int(half);r=c+k
  if l.min()>0 and r.max()<len(d):frames.append((d[r]-d[l]-shift)%29)
 z=np.array(frames);print(name,'records',len(z),'width',w,'pairs',z.size,flush=True)
 actual=calc(z[None])[0];null=np.vstack([calc(rng.permuted(np.tile(z,(100,1,1)),axis=2)) for _ in range(N//100)]);mu=null.mean(0);sd=null.std(0);zz=(actual-mu)/sd;nullmax=((null-mu)/sd).max(1);print('models (.6 LR,RL,.8 LR,RL,1 LR,RL) logLR',actual.round(3),'z',zz.round(3),'family p',(1+sum(nullmax>=zz.max()))/(N+1),flush=True)
 for f in [1,.9,.8,.6]:
  planted=np.empty((100,len(z),w),int)
  for i in range(100):
   for j in range(len(z)):
    t=held[rng.integers(len(held))];s=rng.integers(len(t)-2*w+1);q=t[s:s+2*w];a=(G[q[1::2]]-G[q[::2]])%29;bad=rng.random(w)>=f;a[bad]=rng.integers(29,size=bad.sum());planted[i,j]=a
  v=calc(planted,[2])[:,0];sh=np.stack([calc(rng.permuted(planted,axis=2),[2])[:,0] for _ in range(9)]);print('planted fidelity',f,'fixed .8 LR top 1 of 10 fraction',round(np.mean(np.all(v>sh,axis=0)),3),'mean gain over paired shuffle',round(float((v-sh.mean(0)).mean()),3),flush=True)
