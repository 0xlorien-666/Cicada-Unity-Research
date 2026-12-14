from pathlib import Path
import numpy as np
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('# Train on solved')[0])
pages={p['number']:p['text'] for s in range(7,18) for p in D[s]['pages']}
a=np.r_[seq(pages[6])[82:],seq(pages[7])[:194]]; h=seq(text(15)); G=np.arange(308).reshape(14,22); b=a[G[:,::-1].ravel()]
k=2;r=np.r_[G[k,k:22-k],G[k+1:14-k,21-k],G[13-k,k:21-k][::-1],G[k+1:13-k,k][::-1]]; x=b[r].astype(int);y=h[r].astype(int); m=x==y; q=~m
print('ring positions clockwise',r+1); print('anchor slots',np.flatnonzero(m)+1,'addresses',r[m]+1);print('source',x); print('target',y);print('diff counts on mismatches',np.bincount((y[q]-x[q])%29,minlength=29));print('F targets',r[y==0]+1)
# all invertible affine transforms except identity; fixed anchors excluded.
M=np.array([(i,j) for i in range(1,29) for j in range(29) if (i,j)!=(1,0)]); pred=(M[:,0,None]*x+M[:,1,None])%29; matches=(pred==y)&q
cnt=matches.sum(1); order=np.argsort(-cnt,kind='stable');print('top affine',[(M[i].tolist(),int(cnt[i]),(r[matches[i]]+1).tolist()) for i in order[:10]])
for u,v in [(1,3),(28,28),(28,2),(27,0),(14,0),(1,12),(1,15),(1,24),(1,28)]:
 t=(u*x+v)%29==y; print('known',u,v,'extra',sum(t&q))
# null preserve anchors, source values, target inventory; permute unmatched targets, rejecting any new anchors, using swap chain independent random streams.
rng=np.random.default_rng(3301); B=20000; z=np.tile(y,(B,1)); inds=np.flatnonzero(q)
for _ in range(400):
 i=rng.choice(inds,B); j=rng.choice(inds,B); row=np.arange(B); good=(z[row,j]!=x[i])&(z[row,i]!=x[j]); ii=i[good];jj=j[good];rr=row[good]; tmp=z[rr,ii].copy();z[rr,ii]=z[rr,jj];z[rr,jj]=tmp
assert np.all((z==x)==m)
# all affine family p and train/holdout split across opposite semicircles (ties lexicographic)
res=[]; held=[]; held_rev=[]; shiftmax=[]; shifts=M[:,0]==1
for t in np.array_split(z,100):
 v=(t[:,None,:]==pred[None,:,:])&q
 res.extend(v.sum(-1).max(-1));shiftmax.extend(v[:,shifts,:].sum(-1).max(-1));
 ix=v[:,:,:26].sum(-1).argmax(1);held.extend(v[np.arange(len(t)),ix,26:].sum(-1));ix=v[:,:,26:].sum(-1).argmax(1);held_rev.extend(v[np.arange(len(t)),ix,:26].sum(-1))
p=lambda values,obs:(1+sum(np.asarray(values)>=obs))/(B+1)
print('affine best',cnt.max(),'null mean',np.mean(res),'family p',p(res,cnt.max())); print('shift best',cnt[shifts].max(),'null mean',np.mean(shiftmax),'p',p(shiftmax,cnt[shifts].max()))
for rev,vals in [(False,held),(True,held_rev)]:
 train=slice(26,None) if rev else slice(None,26);test=slice(None,26) if rev else slice(26,None); i=matches[:,train].sum(1).argmax(); obs=matches[i,test].sum();print('train reverse',rev,'rule',M[i],'train',matches[i,train].sum(),'test',obs,'test candidates',q[test].sum(),'null mean',np.mean(vals),'p',p(vals,obs))
# fixed candidate functions that are not affine: inversion, GP residue, J2, J4, plus V4 orbit equality.
inv=np.array([0]+[pow(i,-1,29) for i in range(1,29)]);g=gp[x]%29
for name,pred2 in [('inverse',inv[x]),('negative inverse',-inv[x]%29),('GP',g),('J1',(g-1)%29),('J2',(g*g-1)%29),('J4',(g**4-1)%29)]:print(name,'extra',sum((pred2==y)&q))
# matching V4 groups under any of three nonidentity transforms (per-pair model, not a single rule)
v4=lambda yy:((yy==-x%29)|(yy==inv[x])|(yy==-inv[x]%29))&q
obs=v4(y).sum(); vv=v4(z).sum(-1);print('V4 union',obs,'expected',vv.mean(),'p',p(vv,obs))
# transfer best affine on ring3 to other rings while preserving exact matches
best=M[order[0]]; pp=(best[0]*b+best[1])%29;R=np.minimum.reduce([G//22,13-G//22,G%22,21-G%22]).ravel(); print('transfer extra per ring',[(i+1,int(sum((R==i)&(b!=h)&(pp==h)))) for i in range(7)])
# Compare remaining 44 differences in ring 3 with the 44 differences of ring 4, in perimeter order.
k=3;r4=np.r_[G[k,k:22-k],G[k+1:14-k,21-k],G[13-k,k:21-k][::-1],G[k+1:13-k,k][::-1]];d3=(y[q]-x[q])%29;d4=(h[r4]-b[r4])%29
assert len(d3)==len(d4)==44
models=[]; names=[]
for rev in [False,True]:
 for sign in [1,-1]:
  for shift in range(44):
   models.append(sign*np.roll(d4[::-1] if rev else d4,shift)%29);names.append((rev,sign,shift))
models=np.array(models); n=(models==d3).sum(1); print('ring3 leftovers -> ring4 diff zero phase',n[0], 'best',n.max(), names[n.argmax()]);vals=[]
for t in np.array_split(z,100):vals.extend((((t[:,q]-x[q])%29)[:,None,:]==models[None,:,:]).sum(-1).max(-1))
print('ring handoff null mean',np.mean(vals),'family p',p(vals,n.max()))
