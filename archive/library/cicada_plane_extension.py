from pathlib import Path
import ast,json,numpy as np
from collections import Counter
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
D=json.loads((R/'cicada_plane_inputs.json').read_text());raw={int(k):np.array(v['indices']) for k,v in D.items()}
k=np.array([A.index(c) for c in 'ᚠᛁᚱᚠᚢᛗᚠᛖᚱᛖᚾᚠᛖ']);dec={**raw,1:28-raw[1],8:(31-raw[8])%29,14:(raw[14]-k[(np.arange(len(raw[14]))+D['14']['previous_len']-2)%len(k)])%29}
sel=[1,8,12,14,15];coords=np.array(np.unravel_index(np.arange(729),(9,9,9))).T;plane=coords@np.array([4,-2,1])%9
T=np.array([[P[x[plane==i]].sum(),x[plane==i].sum()] for i in range(9)])
G=np.arange(729).reshape(27,27);pos=np.array([np.delete(np.delete(G,r,axis=0),c,axis=1).ravel() for r in range(27) for c in range(27)])
L=plane[pos];n=81-np.stack([(L==j).sum(1) for j in range(9)],axis=1)
print('removed cross plane sizes',np.unique(n),'LP2 totals',T.sum(0))
reach=[{0}]
for z in range(1,int(n.max())+1):reach.append({t+int(g)*512+i for t in reach[-1] for i,g in enumerate(P)})
for mode,data in [('raw',raw),('decoded',dec)]:
 y=np.concatenate([data[k] for k in sel]);print(mode,'GP/index',P[y].sum(),y.sum(),'F',sum(y==0),'delta',P[x].sum()-P[y].sum(),x.sum()-y.sum())
 hist=np.bincount(x,minlength=29)-np.bincount(y,minlength=29);print('minimum replacements',-hist[hist<0].sum(),'deficits',[(i,int(v)) for i,v in enumerate(hist) if v<0])
 best=0;allok=0;exactbest=0;counts=Counter()
 X=x[pos];a=np.stack([np.stack([(P[X]*(L==j)).sum(1),(X*(L==j)).sum(1)],axis=-1) for j in range(9)],axis=1)
 for flip in [False,True]:
  for rot in range(4):
   z=np.rot90(y.reshape(26,26).T if flip else y.reshape(26,26),rot).ravel();e=np.stack([np.stack([(P[z]*(L==j)).sum(1),(z*(L==j)).sum(1)],axis=-1) for j in range(9)],axis=1);d=T[None,:,:]-e
   exactbest=max(exactbest,int((e==a).all(2).sum(1).max()))
   ok=np.array([[0<=i<=28*c and 2*c<=g<=109*c and int(g)*512+int(i) in reach[c] for (g,i),c in zip(row,nn)] for row,nn in zip(d,n)]);s=ok.sum(1);best=max(best,int(s.max()));allok+=sum(s==9);counts.update(s.tolist())
 print('5832 layouts: exact crop max',exactbest,'feasible planes max',best,'all nine feasible',allok,'hist',dict(sorted(counts.items())))
def literals(file,names):
 out={}
 for node in ast.parse((R/file).read_text()).body:
  if isinstance(node,ast.Assign) and isinstance(node.value,ast.Constant):
   for target in node.targets:
    if isinstance(target,ast.Name) and target.id in names:out[target.id]=node.value.value
 return [out[k] for k in names]
sections=[('opening',pages),('Wing31-32',literals('hollow_boundary_frontier.py',['p31','p32'])),('Hollow54-55',literals('hollow_cancellation_audit.py',['raw54','raw55']))]
rng=np.random.default_rng(676729);N=10000
for label,pp in sections:
 y=[];cuts={0};ranges=[]
 for s in pp:
  start=len(y)
  for c in s:
   if c in A:y.append(A.index(c))
   elif c in '-.':cuts.add(len(y))
  ranges.append(np.arange(start,len(y)))
 y=np.array(y);cuts.add(len(y));cuts=sorted(cuts);st=np.array(cuts[:-1]);en=np.array(cuts[1:]);a,b=np.triu_indices(len(st),1);d=(en-st)[a]!=(en-st)[b];a,b=a[d],b[d]
 def stat(z):
  g=np.r_[0,np.cumsum(P[z])];q=np.r_[0,np.cumsum(z)];gg=g[en]-g[st];ii=q[en]-q[st];h=(gg[a]==gg[b])&(ii[a]==ii[b]);return (sum(h),len(set(zip(gg[a[h]],ii[a[h]]))))
 obs=np.array(stat(y));null=[];blocks=[group[y[group]!=0] for group in ranges]
 for _ in range(N):
  z=y.copy()
  for group in blocks:z[group]=rng.permutation(z[group])
  null.append(stat(z))
 null=np.array(null);print('word replication',label,'runes',len(y),'words',len(st),'observed',obs.tolist(),'mean',null.mean(0).tolist(),'p',((1+(null>=obs).sum(0))/(N+1)).tolist())
