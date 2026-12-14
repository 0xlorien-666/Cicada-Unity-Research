from pathlib import Path
exec(Path(__file__).with_name('digraph_path_audit.py').read_text().split('obs=stats(G)')[0])
X=G.reshape(6,273); rng=np.random.default_rng(2013)
print('alphabet split',[(latin[i],int(gp[i]),int(op[i])) for i in multi]);print('high prime sum',gp[20:].sum());print('page high counts',[(p,int((r>=20).sum()),int((r>=20).sum()*29),int(gp[r[r>=20]].sum())) for p,r in zip(ids,X)])

def stat(x,details=False):
 f=x.T; n=(src[f]>=0).sum(1); s=op[f].sum(1); vv=V[f].sum(1); q=(n>=2)&(s==0)&~(vv==0).all(1); h=np.stack([(f==i).sum(1) for i in multi],1); high=(f>=20).sum(1); m=(n>=2); both=q[:-180]&q[180:]; same=(h[:-180]==h[180:]).all(1)
 # binary gap high mask: adjacent reflected pairs with same high-count, all high/low, lag180 exact 6-bit masks
 masks=(f>=20)@ (2**np.arange(6));
 out=np.array([q.sum(),both.sum(),(both&same).sum(),((both&same)&(np.arange(93)+1+np.arange(93)+181==274)).sum(), (m&(vv==0).all(1)).sum(), (masks[:-180]==masks[180:]).sum(),(high==0).sum()+(high==6).sum(), (high[:-180]==high[180:]).sum()])
 if details:
  print('cancellations',[(int(j+1),[latin[i] for i in f[j]],int(gp[f[j]].sum()),int(high[j]),int(masks[j])) for j in np.flatnonzero(q)])
  print('lag180 exact masks', (np.flatnonzero(masks[:-180]==masks[180:])+1).tolist());print('high count histogram',np.bincount(high,minlength=7).tolist());print('gap boundaries 21,200,201, and reflection',[(j,[latin[i] for i in f[j-1]],int(gp[f[j-1]].sum()),int(high[j-1])) for j in [21,74,200,201,47,134,227]])
 return out
obs=stat(X,True);print('stat names scalar-only, lag180 scalar pair, same ops, reflected, balanced, highmask exact lag180, extreme mask, same highcount lag180');print('obs',obs)
for mode in ['whole','circular','row']:
 res=[]
 for _ in range(4999):
  y=X.copy()
  for r in y:
   if mode=='whole':
    j=np.flatnonzero(r!=0);r[j]=rng.permutation(r[j])
   elif mode=='circular':r[:]=np.roll(r,rng.integers(273))
   else:r[:]=r.reshape(7,39)[rng.permutation(7)].ravel()
  res.append(stat(y))
 res=np.array(res);print(mode,'mean',res.mean(0),'ge',np.sum(res>=obs,0),'le',np.sum(res<=obs,0),'conditional 3 scalar',sum(res[:,0]==3),sum((res[:,0]==3)&(res[:,2]>=1)))
# Independent gap mask as a partition, applied to prior selected column hits.
print('column high counts, low sum, high sum, high sum mod29')
for p,k,j in [(17,7,6),(25,7,22),(41,7,10),(25,21,4),(11,7,15),(11,7,35),(25,7,20)]:
 r=P[p].reshape(k,-1)[:,j-1]; print(p,k,j,[latin[i] for i in r],int((r>=20).sum()),int(gp[r[r<20]].sum()),int(gp[r[r>=20]].sum()),int(gp[r[r>=20]].sum()%29))
# Score fixed partition-driven keystreams trained on solved LP1 and checked on LP2 solved, no brute-force alphabet reassignment.
C=np.ones((29,29))
for i in range(7):
 r=decode(i);np.add.at(C,(r[:-1],r[1:]),1)
L=np.log(C/C.sum(1,keepdims=True));
def score(r): return L[r[:-1],r[1:]].mean()
keys=[ps[20:200],np.r_[ps[:20],ps[200:464]],ps[:20],ps[20:29],ps[200:460],ps[460:464]]
# Treat membership in missing range as a state and change which stream advances. Test exact historic streams, using index rather than prime as alternative.
def models(r):
 n=len(r); h=r>=20; t=np.arange(n); local=np.where(h,np.cumsum(h)-1,np.cumsum(~h)-1); out=[]
 for rev in [False,True]:
  for pos in [t,local]:
   for A,B in [(0,1),(1,0),(2,3),(3,2),(4,5),(5,4)]:
    for useidx in [False,True]:
     a0,b0=keys[A],keys[B]
     if useidx:a0=np.searchsorted(ps,a0)+1;b0=np.searchsorted(ps,b0)+1
     if rev:a0=a0[::-1];b0=b0[::-1]
     k=np.where(h,a0[pos%len(a0)],b0[pos%len(b0)])
     for sign in [-1,1]:
      for offset in [0,1]:
       y=(r+sign*(k-offset))%29;out.append(y)
 return np.array(out)
for p in ids+[56,57]:
 r=P.get(p)
 if r is None:r=next(r for i in [16,17] for pp,t,r in page_arrays(i) if pp['number']==p)
 v=models(r); sc=L[v[:,:-1],v[:,1:]].mean(1); best=sc.max();ex=0
 for _ in range(299):
  y=r.copy();j=np.flatnonzero(y!=0);y[j]=rng.permutation(y[j]);w=models(y);ex+=L[w[:,:-1],w[:,1:]].mean(1).max()>=best
 print('state cipher',p,'models',len(v),'raw',score(r),'best',best,'null>=',ex,'/299')
