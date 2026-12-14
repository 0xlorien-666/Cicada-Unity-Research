from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
rng=np.random.default_rng(331)
# Use LP1 only for training; reserve solved LP2 for a check of the model.
counts=np.full((29,29),0.5)
for i in range(7):
 x=decode(i);np.add.at(counts,(x[:-1],x[1:]),1)
B=counts/counts.sum(1,keepdims=True); pi=counts.sum(1);pi/=pi.sum();R=(gp[None,:]-gp[:,None])%29
pr=np.bincount(R.ravel(),weights=(pi[:,None]*pi[None,:]).ravel(),minlength=29)
log=np.log(29*pr)
# Each row of records stores pairs in centre-out order, dropping boundary-incomplete pairs.
units={'U33B':(raw(13)[91:1559],80,79,28,15,False),'U54':(raw(15),50,11,25,12,True),'U06':(raw(8)[812:],80,38,28,12,False),'U03A':(raw(8)[:119],50,18,25,12,True)}
def records(x,period,phase,kmax,shift,single):
 dd=np.r_[0,np.diff(x)%29];recs=[]
 for c in range(phase-period,len(x)+period,period):
  k=np.arange(1,kmax+1) if single else np.arange(kmax)
  l=c-k if single else c-1-k;r=c+k
  good=(l>0)&(r>0)&(l<len(x))&(r<len(x));l=l[good];r=r[good]
  if len(l):recs.append((l,r,(dd[r]-dd[l]-shift)%29))
 return dd,recs
# HMM evidence: paired letters adjacent in alternating centre-out order. Compare with independent letters.
# This marginalises over ALL 29^2 candidate letter pairs, not a best-looking decode.
def mats(f,rev=False):
 rr=(-R)%29 if rev else R
 return np.array([B*((1-f)/29+f*(rr==v)) for v in range(29)]), np.array([(1-f)/29+f*(rr==v) for v in range(29)])
def score_batch(obs,f,rev=False):
 M,E=mats(f,rev); q=np.einsum('i,vij,j->v',pi,E,pi)
 a=np.broadcast_to(pi,(len(obs),29)).copy();sc=np.zeros(len(obs))
 for j in range(obs.shape[1]):
  a=np.einsum('bi,bij->bj',a,M[obs[:,j]]);s=a.sum(1);sc+=np.log(s)-np.log(q[obs[:,j]]);a=(a/s[:,None])@B
 return sc
for name,(x,period,phase,kmax,shift,single) in units.items():
 dd,recs=records(x,period,phase,kmax,shift,single);v=np.concatenate([v for l,r,v in recs]); l=np.concatenate([l for l,r,v in recs]);r=np.concatenate([r for l,r,v in recs]);obs=log[v].sum();null=np.array([log[(dd[r]-rng.permutation(dd[l])-shift)%29].sum() for _ in range(4999)])
 print(name,'length',len(x),'records',[(len(v),int(l[0]),int(r[0])) for l,r,v in recs],'pairs',len(v),'link LLR',round(obs,3),'null mean',round(null.mean(),3),'p',(1+sum(null>=obs))/5000,flush=True)
 # Primary f=.9, four fixed pair orders: left/right first, centre-out/outside-in. Independent null simulated conditional on each record length, with observed marginal shuffled as additional control.
 for f in [1.,.9,.7]:
  N=1000; act=[]; sims=[]; plants=[]; shuffles=[]
  # common simulated data across orders, maximum across orders used for calibration
  for rev in [False,True]:
   for inward in [False,True]:
    actual=0.;sn=np.zeros(N);spower=np.zeros(N);ss=np.zeros(N)
    for _,_,vv in recs:
     v=vv[::-1] if inward else vv; n=len(v)
     actual+=score_batch(v[None,:],f,rev)[0]
     # iid under chosen letter marginal, same noisy pair-copy model
     _,E=mats(f,rev);q=np.einsum('i,vij,j->v',pi,E,pi);q/=q.sum()
     no=rng.choice(29,(N,n),p=q);sn+=score_batch(no,f,rev)
     sh=np.array([rng.permutation(v) for _ in range(N)]);ss+=score_batch(sh,f,rev)
     # Markov positive controls generated using the same language model (optimistic power)
     letters=np.empty((N,2*n),int);letters[:,0]=rng.choice(29,N,p=pi)
     for j in range(1,2*n):letters[:,j]=(rng.random(N)[:,None]>np.cumsum(B[letters[:,j-1]],axis=1)).sum(1)
     pl=R[letters[:,::2],letters[:,1::2]];pl=(-pl)%29 if rev else pl;noise=rng.random(pl.shape)>f;pl[noise]=rng.integers(29,size=noise.sum());spower+=score_batch(pl,f,rev)
    act.append(actual);sims.append(sn);plants.append(spower);shuffles.append(ss)
  cut=np.quantile(np.max(sims,axis=0),.95);cut2=np.quantile(np.max(shuffles,axis=0),.95);best=np.argmax(act)
  print('  fidelity',f,'scores',np.round(act,3).tolist(),'max iid p',round((1+sum(np.max(sims,axis=0)>=max(act)))/(N+1),4),'shuffled p',round((1+sum(np.max(shuffles,axis=0)>=max(act)))/(N+1),4),'95% cutoff',round(cut,3),'model-based power',np.round(np.mean(np.array(plants)>cut,axis=1),3).tolist(),'shuffle cutoff',round(cut2,3),flush=True)
