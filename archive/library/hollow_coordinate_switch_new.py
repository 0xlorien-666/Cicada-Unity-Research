import numpy as np
from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('H=seq(text(15))')[0])
H=seq(text(15)); idx=np.arange(308).reshape(14,22)[3:-3,3:-3].ravel()[::-1]; u,v=H[idx[:64]],H[idx[64:]]
I=np.arange(29); cycle=np.array([pow(27,j,29) for j in range(28)]); log=np.full(29,-1); log[cycle]=np.arange(28)
print('cycle',cycle.tolist()); print('core log differences histogram',np.bincount((log[v]-log[u])%28,minlength=28).tolist());print('core additive differences histogram',np.bincount((v-u)%29,minlength=29).tolist())
old=v==27*u%29; rem=np.flatnonzero(~old); print('core F',sum(u==0),sum(v==0),'old hits',sum(old),'residual',len(rem))
# Fixed family: signed steps 1,7, and quarter-turn in both coordinate systems; log zero left fixed.
labels=[]; maps=[]
for d in [1,-1,7,-7,14,-14]:
 labels += [('index',d),('log',d)]; maps += [(I+d)%29,I*pow(27,d%28,29)%29]
# remove repeated map
unique=[]; seen=set()
for l,m in zip(labels,maps):
 if tuple(m) not in seen:unique.append((l,m));seen.add(tuple(m))
labels=[l for l,m in unique]; maps=np.array([m for l,m in unique]);pred=maps[:,u]
resid_counts=(pred[:,rem]==v[rem]).sum(1); print('residual fixed rules',list(zip(labels,resid_counts.tolist())))
# Additional two-channel relations: exponent and index differences in same pair; also fixed CRT component agreements after known +1.
def stat(q):
 x=q[:,rem]; z=u[rem]; du=(x-z)%29; dl=(log[x]-log[z])%28
 exact=(x[:,None,:]==pred[None,:,rem]).sum(2); # no zeros in core
 return np.c_[exact,((dl-1)%7==0).sum(1),((dl-1)%4==0).sum(1),(du==dl).sum(1),((du%7)==(dl%7)).sum(1)]
obs=stat(v[None])[0];print('resid fixed plus CRT7 CRT4 sameDiff mod7Diff',obs.tolist())
rng=np.random.default_rng(2714); chunks=[]; kept=0
# randomize residual inventory only, reject extra known-rule matches so match mask fixed exactly
for _ in range(200):
 q=np.tile(v,(500,1));q[:,rem]=rng.permuted(q[:,rem],axis=1);q=q[~np.any(q[:,rem]==pred[labels.index(('log',1)),rem],axis=1)];chunks.append(stat(q));kept+=len(q)
a=np.concatenate(chunks); print('conditional controls',kept,'mean',a.mean(0).round(3).tolist(),'tails',(a>=obs).sum(0).tolist());
keep=np.std(a,axis=0)>0; cal=a[:len(a)//4]; test=a[len(a)//4:]; mu=cal.mean(0); sd=cal.std(0); keep=sd>0; zs=(obs[keep]-mu[keep])/sd[keep]; zn=(test[:,keep]-mu[keep])/sd[keep];print('max standardized',zs.max(),'family',sum(zn.max(1)>=zs.max()),len(test))
# Geometry switch learning: choose separate best rules by column half, row half or parity, train on complementary row or col parity, held-out score. Exclude known -2 pairs.
row=np.arange(64)//16; col=np.arange(64)%16
masks=[('column half',col//8,row%2),('row half',row//2,col%2),('column parity',col%2,row%2),('row parity',row%2,col%2)]
valid=np.array([i for i,l in enumerate(labels) if l!=('log',1)])
def cv(q):
 M=q[:,None,:]==pred[None,:,:];out=[]
 for _,states,folds in masks:
  ss=np.zeros(len(q),int)
  for f in [0,1]:
   for s in [0,1]:
    tr=rem[(states[rem]==s)&(folds[rem]==f)]; te=rem[(states[rem]==s)&(folds[rem]!=f)]
    best=valid[M[:,valid][:,:,tr].sum(2).argmax(1)];ss+=M[np.arange(len(q)),best][:,te].sum(1)
  out.append(ss)
 return np.array(out).T
ob=cv(v[None])[0]; print('switch CV',[(m[0],int(o)) for m,o in zip(masks,ob)])
rs=[]
for _ in range(100):
 q=np.tile(v,(500,1));q[:,rem]=rng.permuted(q[:,rem],axis=1);q=q[~np.any(q[:,rem]==pred[labels.index(('log',1)),rem],axis=1)];rs.append(cv(q))
b=np.concatenate(rs);print('switch CV null mean',b.mean(0).round(3).tolist(),'tails',(b>=ob).sum(0).tolist(),'max family',sum(b.max(1)>=ob.max()),len(b))
# Cross-page holdout: later -> earlier, lag 215, disjoint from 128-core and exclude known -2 hits and zeros for log.
late=np.arange(232,308);early=late-215;ok=~np.isin(late,idx)&~np.isin(early,idx)&(H[late]!=0)&(H[early]!=0);x=H[late[ok]];y=H[early[ok]];rm=y!=27*x%29;x=x[rm];y=y[rm];print('crosspage disjoint nonmatching nonzero pairs',len(x)); best=valid[resid_counts[valid].argmax()]; oo=int((maps[best,x]==y).sum()); print('core residual best',labels[best],int(resid_counts[best]),'holdout',oo);q=np.tile(y,(30000,1));q=rng.permuted(q,axis=1);q=q[~np.any(q==27*x%29,axis=1)];vals=(q==maps[best,x]).sum(1);print('holdout mean',vals.mean(),'tail',sum(vals>=oo),len(vals))
# Ordered composition of the two coordinate steps (addition +/-7, multiplication 27 or inverse 14).
lab=[];pp=[]
for a in [7,-7]:
 for m in [27,14]:
  lab.extend([(a,m,'add then multiply'),(a,m,'multiply then add')]);pp.extend([m*(u+a)%29,(m*u+a)%29])
pp=np.array(pp); oo=(pp[:,rem]==v[rem]).sum(1);print('ordered composite residual',list(zip(lab,oo.tolist())))
rr=[]
for _ in range(100):
 q=np.tile(v,(500,1));q[:,rem]=rng.permuted(q[:,rem],axis=1);q=q[~np.any(q[:,rem]==27*u[rem]%29,axis=1)];rr.append((q[:,None,rem]==pp[None,:,rem]).sum(2))
rr=np.concatenate(rr);print('composition null max tail',sum(rr.max(1)>=oo.max()),len(rr),'individual mean',rr.mean(0).round(3).tolist())
