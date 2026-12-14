from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import permutations
from collections import Counter
T=1325734783; C=1294272797; S=T+380; U=845145127; M=1595277641
P={p['number']:r for i in range(7,16) for p,t,r in page_arrays(i)}
Q=[11,17,21,25,41,44]; targets={1031,1033,1229,1259,3299,3301}
print('Fixed coordinate checks: source, modulus, split, target hits across all unsolved pages (prefix/suffix)')
for n in [T,C,S,U,M]:
 for m in [1033,3301,273,404,421]:
  k=n%m
  hits=[(p,side,k,int(gp[v].sum())) for p,r in P.items() if 0<k<len(r) for side,v in [('first',r[:k]),('last',r[-k:])] if gp[v].sum() in targets]
  print(n,m,k,hits)
print('Timestamp differences and derived values')
for n in [T-C,S-C,S-T,T-10270,T//3301,T//1033, C//3301, int(sp.totient(T)),int(sp.totient(T))//29]:
 f=sp.factorint(n);print(n,dict(f),'mod29',n%29,'hex',hex(n),'oct',oct(n))
print('Prime-factor-index channels as coordinates, only first/last extraction')
for n in [T,C,S,U,M]:
 f=sp.factorint(n); indices=[int(sp.primepi(p)) for p,e in f.items() for _ in range(e)]
 for k in sorted(set(indices+[sum(indices)])):
  hits=[(p,side,k,int(gp[v].sum())) for p,r in P.items() if 0<k<len(r) for side,v in [('first',r[:k]),('last',r[-k:])] if gp[v].sum() in targets]
  if hits:print(n,k,hits)
# Cross model search from prior turn, but choose on complete page 0, test page 1 and 2 independently; controls repeat search.
c=np.ones((29,29)); u=np.ones(29)
for i in solved:
 x=decode(i);np.add.at(c,(x[:-1],x[1:]),1);np.add.at(u,x,1)
log=np.log(c/c.sum(1,keepdims=True)); uni=np.log(u/u.sum()); adj=log-uni[None,:]
keys=[]
for n in [T,U,M,S]:
 fs=[int(p) for p,e in sp.factorint(n).items() for _ in range(e)]
 for label,k in [('factor',fs),('index',[int(sp.primepi(p)) for p in fs]),('totient',[p-1 for p in fs])]:
  for perm in sorted(set(permutations(k))):keys.append((n,label,perm))
K=np.array([np.resize(k,729)%29 for _,_,k in keys]);K=np.concatenate([K,-K])%29
x=np.concatenate([P[p] for p in [0,1,2]]); ends=np.cumsum([len(P[p]) for p in [0,1,2]]); starts=np.r_[0,ends[:-1]]
def scores(y,mat):return np.stack([mat[y[:,a:b-1],y[:,a+1:b]].mean(1) for a,b in zip(starts,ends)],axis=1)
def ev(k,mat):
 z=scores((x+k)%29,mat); j=int(z[:,0].argmax());return z[j],j
rng=np.random.default_rng(3301);B=999
for mat,name in [(log,'conditional bigram'),(adj,'unigram-adjusted bigram')]:
 obs,j=ev(K,mat); null=np.array([ev(rng.permutation(29)[K],mat)[0] for _ in range(B)]); print('Cross page0 training',name,'model',keys[j%len(keys)],'sign',1 if j<len(keys) else -1,'scores',obs,'raw',scores(x[None,:],mat)[0],'null individually',np.sum(null>=obs,0),'null holdout weighted',sum(null[:,1:]@np.diff(np.r_[0,ends])[1:]>=obs[1:]@np.diff(np.r_[0,ends])[1:]))
 old=np.resize([2292,33,16,2,2],729); old=(-old)%29; print('previous fixed Cross winner scores',scores(((x+old)%29)[None,:],mat)[0]);print('solved scores',[(i,round(float(mat[decode(i)[:-1],decode(i)[1:]].mean()),5)) for i in solved])
# Test fixed timestamp coordinates against random coordinate choices, using all unsolved pages, same extraction and target set.
coords=sorted({n%m for n in [T,C,S,U,M] for m in [1033,3301,273,404,421] if 0<n%m<max(map(len,P.values()))})
lookup=Counter()
for r in P.values():
 v=gp[r]
 for cs in [np.cumsum(v),np.cumsum(v[::-1])]:
  for k in np.flatnonzero(np.isin(cs[:-1],list(targets)))+1:lookup[int(k)]+=1
print('distinct coordinates',coords,'observed target hits',sum(lookup[k] for k in coords),'all coordinate hit counts',sorted(lookup.items()))
# Match coordinates with uniform choices within same maximum, broad descriptive control.
N=max(coords); obs=sum(lookup[k] for k in coords); null=np.array([sum(lookup[int(k)] for k in rng.choice(np.arange(1,N+1),len(coords),replace=False)) for _ in range(9999)])
print('coordinate random null >= obs',sum(null>=obs),'mean',null.mean(),'N',N)
# Explicit suffix check and F-fixed null at page 39.
r=P[39]; v=gp[r]; ids=np.flatnonzero(v!=2); w=np.tile(v,(19999,1)); w[:,ids]=v[ids][np.argsort(rng.random((len(w),len(ids))),axis=1)]; s39=w[:,-23:].sum(1); print('p39 suffix', ''.join(a[i] for i in r[-23:]), 'values',v[-23:].tolist(),'sum',int(v[-23:].sum()),'index sum',int((r[-23:]+1).sum()),'random exact',sum(s39==1229),'random any target',sum(np.isin(s39,list(targets))))
# Independently regenerate the previous timestamp factor-index hits, then inspect totients.
W=86400; v=np.arange(T-W,T+W+1,dtype=np.int64); rem=v.copy(); sums=np.zeros(len(v),np.int32)
for i,p in enumerate(ps[:259],1):
 ids=np.arange((-int(v[0]))%int(p),len(v),int(p))
 while len(ids):
  rem[ids]//=p;sums[ids]+=i;ids=ids[rem[ids]%p==0]
hits=v[(rem==1)&(sums==259)]
def ifsum(n):return sum(int(sp.primepi(p))*e for p,e in sp.factorint(n).items())
print('phi(T) factor index sum',ifsum(int(sp.totient(T))),'C%421',C%421)
print('conditional nearby factor-index sum 259 then totient factor-index sum', [(int(n-T),ifsum(int(sp.totient(int(n))))) for n in hits])
