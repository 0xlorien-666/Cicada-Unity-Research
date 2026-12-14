from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import combinations
pages={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
nums=[11,17,21,25,41,44]; X=np.array([pages[p] for p in nums]); V=gp[X]; M=V.reshape(6,7,39); Q=X.reshape(6,7,39)
A=[3,16,29]; B=[19,20,21]; T=[279,308,421,1033,1062]
print('Fixed extraction (21 runes each) across six pages')
for p,m in zip(nums,M):
 a1=m[:,A];b1=m[:,B]; print(p,'A',a1.sum(),'B',b1.sum(),'B-A',b1.sum()-a1.sum(),'row deltas',(b1.sum(1)-a1.sum(1)).tolist(),'col A',a1.sum(0).tolist(),'col B',b1.sum(0).tolist())
q=Q[3]; x=q[:,A];y=q[:,B]; print('p25 index matrices',x.tolist(),y.tolist());print('p25 prime matrices',gp[x].tolist(),gp[y].tolist());print('p25 overlap',sum((collections.Counter(x.ravel())&collections.Counter(y.ravel())).values()),'multiplicity signature equal',sorted(collections.Counter(x.ravel()).values())==sorted(collections.Counter(y.ravel()).values()))
# fixed local transformations on 7x3 groups (cyclic rows and columns, reversals, 21-position affine perms), score equality after affine alphabet mapping; chosen p25 model validated elsewhere
perms=set()
for rev in [False,True]:
 for rev2 in [False,True]:
  ix=np.arange(21).reshape(7,3)[::(-1 if rev else 1),::(-1 if rev2 else 1)]
  for i in range(7):
   for j in range(3):perms.add(tuple(np.roll(ix,(i,j),(0,1)).ravel()))
for a1 in range(1,21):
 if math.gcd(a1,21)==1:
  for b1 in range(21):perms.add(tuple((a1*np.arange(21)+b1)%21))
P=np.array(sorted(perms)); maps=np.array([(a1*np.arange(29)+b1)%29 for a1 in range(1,29) for b1 in range(29)])
def compare(x,y):
 xx=x.ravel()[P]; yy=y.ravel(); # for each permutation and slope, find most common shift
 d=(yy[None,None,:]-np.arange(1,29)[None,:,None]*xx[:,None,:])%29
 count=np.zeros(d.shape[:2]+(29,),np.int16)
 np.add.at(count,(np.arange(len(P))[:,None,None],np.arange(28)[None,:,None],d),1)
 i,j,k=np.unravel_index(count.argmax(),count.shape)
 return int(count[i,j,k]),(int(i),int(j+1),int(k))
s,best=compare(x,y); i,j,k=best;print('p25 affine alignment',len(P)*812,s,'perm',P[i].tolist(),'a,b',j,k)
for p,q in zip(nums,Q):print('fixed learned alignment',p,int(np.sum((j*q[:,A].ravel()[P[i]]+k)%29==q[:,B].ravel())))
rng=np.random.default_rng(13572);ex=0; Bn=399
for _ in range(Bn):ex+=compare(x,rng.permutation(y.ravel()))[0]>=s
print('alignment shuffle Y',ex,'/',Bn)
# page17 vs25 adjacent sum: frequency overlap, parity, aligned differences; compare all pairs
for i,j in combinations(range(6),2):
 d=V[j]-V[i]; ov=sum((collections.Counter(X[i])&collections.Counter(X[j])).values()); print('pair',nums[i],nums[j],'delta',d.sum(),'same',np.sum(d==0),'overlap',ov,'F counts',np.sum(X[i]==0),np.sum(X[j]==0),'sum abs',np.abs(d).sum(),'column zero',np.sum(d.reshape(7,39).sum(0)==0),'column +/-1',np.sum(np.abs(d.reshape(7,39).sum(0))==1))
# All compatible pages. Freeze columns 4,17,30 and 20,21,22 in 7x39 only; also generalized relative extraction on all 7-divisible pages.
print('compatible LP2 pages',[(p,len(r)) for p,r in pages.items() if len(r)>0 and len(r)%7==0]);
# bookwide any page 7x3m, exact targets using same adjacency/strided model, all admissible positions
for p,r in pages.items():
 if not len(r) or len(r)%21:continue
 m=gp[r].reshape(7,-1).sum(0);w=len(m); stride=w//3
 u=np.array([m[k]+m[k+stride]+m[k+2*stride] for k in range(stride)]);v=np.array([m[k:k+3].sum() for k in range(w-2)]);
 print('generalized grid',p,len(r),'7col targets',[(k+1,int(t)) for k,t in enumerate(m) if t in T[:3]],'21stride targets',[(k+1,int(t)) for k,t in enumerate(u) if t in T[3:]],'adj targets',[(k+1,int(t)) for k,t in enumerate(v) if t in T[3:]])
# Fixed selectors from page25, evaluate the five remaining pages only.
idx=np.array([0,1,2,4,5]); aidx=np.arange(273).reshape(7,39)[:,A].ravel(); bidx=np.arange(273).reshape(7,39)[:,B].ravel(); W=V[idx]; Z=X[idx]
def stats(w):
 u=w[:,aidx].sum(1);v=w[:,bidx].sum(1)
 return np.array([np.isin(v,[1031,1229,1259]).sum(),np.isin(np.r_[u,v],[1031,1229,1259]).sum(),sum(u[i]==u[j] for i,j in combinations(range(5),2)),sum(np.abs(u[i]-u[j])==0 or np.abs(v[i]-v[j])==0 for i,j in combinations(range(5),2))])
obs=stats(W); ex=np.zeros(4,int);joint=0; Bn=19999
for _ in range(Bn):
 w=W.copy()
 for i in range(5):
  k=np.flatnonzero(Z[i]!=0);w[i,k]=rng.permutation(w[i,k])
 s=stats(w);ex+=s>=obs;joint+=np.all(s>=obs)
print('held-out selectors, parable B, parable either, A duplicate, A or B duplicate',obs.tolist(),ex.tolist(),joint,'/',Bn)
# Base digit carries: aggregate 7x39 column checksums as base29, exact decomposition of net +1
for p in [17,25]:
 r=gp[pages[p]]; cs=r.reshape(7,39).sum(0); lo=cs%29; hi=cs//29; print('base29 column sum',p,'high sum',hi.sum(),'low sum',lo.sum(),'low carry',divmod(int(lo.sum()),29),'total',cs.sum())
print('6 pages total',int(V.sum()),sp.factorint(int(V.sum())))
