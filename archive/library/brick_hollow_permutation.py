from pathlib import Path
exec((Path(__file__).parent/'hollow_instruction_audit.py').read_text().split('H=seq(text(15))')[0])
from itertools import product
pages={p['number']:seq(p['text']) for s in range(7,18) for p in D[s]['pages']}
book=np.concatenate([pages[i] for i in range(56)]); h=np.r_[pages[54][9:],pages[55]].astype(int); n=299; c=29
assert len(h)==n and 9519-848==n*c
rng=np.random.default_rng(29929); B=3000
q=np.tile(h,(B+1,1));
for ids in [np.flatnonzero(h[:223]!=0),np.flatnonzero(h[223:]!=0)+223]: q[1:,ids]=rng.permuted(q[1:,ids],axis=1)
# Row rotation as a bijection of addresses; key choices fixed before scoring.
# Compare adjacent rows with all possible relative shifts; use known solved LP1 bigram model.
labels=[]; results=[]; matches=[]; base=[]
rr=np.arange(n-1); cs=np.arange(c)
for off,layout in product([848,851],['row','column']):
 raw=book[off:off+n*c]; m=raw.reshape(n,c) if layout=='row' else raw.reshape(c,n).T
 # E[i,d] scores row i against next row shifted d places. All 29 columns included.
 E=np.stack([L[m[:-1],np.roll(m[1:],-d,axis=1)].mean(1) for d in range(c)],axis=1)
 J=np.stack([(m[:-1]==np.roll(m[1:],-d,axis=1)).sum(1) for d in range(c)],axis=1)
 base.append((off,layout,float(E[:,0].mean()),int(J[:,0].sum())))
 for reverse in [False,True]:
  v=q[:,::-1] if reverse else q
  for name,k in [('index',v),('GP',gp[v]),('totient',gp[v]-1),('index cumulative',np.cumsum(v,axis=1)),('GP cumulative',np.cumsum(gp[v],axis=1)),('totient cumulative',np.cumsum(gp[v]-1,axis=1))]:
   for sign in [1,-1]:
    ds=(sign*np.diff(k,axis=1))%c
    scores=E[rr,ds]; mm=J[rr,ds]
    labels.append((off,layout,reverse,name,sign));results.append(np.stack([scores[:,::2].mean(1),scores[:,1::2].mean(1)],axis=1));matches.append(mm.sum(1))
# score matrix: simulation x candidates x train/test
s=np.stack(results,axis=1); j=np.stack(matches,axis=1); full=s.mean(2); i=full[0].argmax(); print('baseline vertical',base); print('row shift candidates',len(labels),'best',labels[i],full[0,i], 'raw baseline same',next(b[2] for b in base if b[:2]==labels[i][:2]));print('familywise score tail',sum(full[1:].max(1)>=full[0,i]),B,'mean best',full[1:].max(1).mean()); print('max equality actual',j[0].max(),'tail',sum(j[1:].max(1)>=j[0].max()),B)
# Train one disjoint set of adjacent row pairs, predict the other. Standardize each candidate from controls so no layout advantage.
mu=s[1:1001].mean(0);sd=s[1:1001].std(0); sd[sd==0]=1; zz=(s-mu)/sd
idx0=zz[:,:,0].argmax(1);idx1=zz[:,:,1].argmax(1); ix=np.arange(len(q)); held=(zz[ix,idx0,1]+zz[ix,idx1,0])/2
print('heldout selected',labels[idx0[0]],labels[idx1[0]],'z scores',zz[0,idx0[0],1],zz[0,idx1[0],0], 'combined',held[0],'tail',sum(held[1001:]>=held[0]),2000)
# Actual permutation of rows; stable sort by rune index or prime residue, or offset of row number; Josephus variable step.
def josephus(v):
 remaining=list(range(n)); out=[]; pos=0
 for x in v:
  pos=(pos+int(x))%len(remaining);out.append(remaining.pop(pos))
 return out
# define orders once across layouts
orders=[]; names=[]
for reverse in [False,True]:
 v=q[:,::-1] if reverse else q
 for name,k in [('index',v),('GP residue',gp[v]%29),('index plus address',(v+np.arange(n))%n),('GP plus address',(gp[v]+np.arange(n))%n),('cumulative index',np.cumsum(v,1)%n),('cumulative GP',np.cumsum(gp[v],1)%n)]:
  for sign in [1,-1]:orders.append(np.argsort(sign*k,axis=1,kind='stable'));names.append((reverse,name,sign))
 for name,k in [('index Josephus',v),('GP Josephus',gp[v])]:
  orders.append(np.array([josephus(x) for x in k],dtype=np.int16));names.append((reverse,name,1))
# test only vertical adjacencies; score 29 parallel sequences after rearrangement.
rres=[]; rn=[]
for off,layout in product([848,851],['row','column']):
 raw=book[off:off+n*c];m=raw.reshape(n,c) if layout=='row' else raw.reshape(c,n).T
 W=np.empty((n,n))
 for i in range(n):W[i]=L[m[i][None,:],m].mean(1)
 for nm,o in zip(names,orders):
  assert len(np.unique(o[0]))==n
  rres.append(W[o[:,:-1],o[:,1:]].mean(1));rn.append((off,layout,nm))
rres=np.stack(rres,axis=1);ii=rres[0].argmax();print('row order candidates',len(rn),'best',rn[ii],rres[0,ii],'familywise tail',sum(rres[1:].max(1)>=rres[0,ii]),B,'mean max',rres[1:].max(1).mean());print('best improvement vs same original',rres[0,ii]-next(b[2] for b in base if b[:2]==rn[ii][:2]))
# show actual key as reversible shear. Test the forward transform then inverse on all 8671 addresses.
a=np.arange(n*c).reshape(n,c); b=a[np.arange(n)[:,None],(np.arange(c)[None,:]+h[:,None])%c]; restored=b[np.arange(n)[:,None],(np.arange(c)[None,:]-h[:,None])%c];print('reversible shear',np.array_equal(a,restored),'distinct addresses',len(np.unique(b)))
# Natural additional property: span sums, no inference.
print('span GP',gp[book[848:9519]].sum(),'Hollow index sum',h.sum(),'Hollow GP',gp[h].sum())
