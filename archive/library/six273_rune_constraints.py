from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import combinations,permutations,product
P={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}
N=[11,17,21,25,41,44]; X=np.array([P[p] for p in N]); Q=X.reshape(6,7,3,13); G=X.reshape(6,7,39)
print('page counts',[(p,len(P[p]),int(gp[P[p]].sum())) for p in N])
def f(x):return np.bincount(x.ravel(),minlength=29)
base=[f(x) for x in X]; special=[f(G[N.index(p),:,c-1]) for p,c in [(17,6),(25,22),(41,10),(11,15),(11,35),(25,20)]]
A=[f(q[:,:,3]) for q in Q]; B=[f(g[:,19:22]) for g in G]; triples=[f(Q[5,r,:,3]) for r in [1,2,3]]
sets=[('pages',base),('plus six columns',base+special),('plus fixed A/B on all six',base+special+A+B),('plus 217 rows and alphabet total',base+special+A+B+triples+[np.ones(29,int)]),('all strided 21-rune blocks', [f(Q[i,:,:,k]) for i in range(6) for k in range(13)])]
for label,rows in sets:
 from sympy.polys.matrices import DomainMatrix
 mat=DomainMatrix.from_Matrix(sp.Matrix(np.array(rows))).to_field(); ns=mat.nullspace().to_Matrix(); fixed=[j for j in range(29) if all(ns[i,j]==0 for i in range(ns.rows))]; print(label,'equations',len(rows),'rank',29-ns.rows,'fixed',[(a[j],int(gp[j])) for j in fixed], 'nullity',ns.rows,flush=True)
R=Q[5,1:4,:,3]; print('217 rows symbols',R.tolist(),'primes',gp[R].tolist()); pset=set(map(int,gp)); solutions=[]
for u,v,w in product(pset,repeat=3):
 b=217-2*u; e=217-u-v; h=217-v-w
 vals=[u,b,v,w,h,e]
 if set(vals)<=pset and len(set(vals))==6:solutions.append(vals)
print('local 217 triple assignments',len(solutions),'order original labels',[103,11,97,83,37,17]); print('individual domains',[sorted(set(r[i] for r in solutions)) for i in range(6)])
F=np.array([(m*pow(int(c),e,29)+b)%29 for e in range(1,29) if math.gcd(e,28)==1 for m in range(1,29) for b in range(29) for c in range(29)]).reshape(-1,29); V=gp[F]; E=np.array([special[0]-special[1],special[0]-special[2],special[4]-special[5],A[4]-A[5],triples[0]-triples[1],triples[0]-triples[2]])
keep=np.ones(len(F),bool)
for row in E:
 keep &= V@row==0; print('equality constraints survivors',keep.sum())
for lbl,rows,targets in [('twin exact', [B[0],A[3]],[1031,1033]),('twin exact plus equalities',[B[0],A[3],*E],[1031,1033,*([0]*len(E))]),('all observed sums',base+special+A+B+triples,None)]:
 m=np.array(rows); y=m@gp if targets is None else np.array(targets); hits=np.flatnonzero(np.all(V@m.T==y,axis=1)); print(lbl,len(hits),'identity only',len(hits)==1 and np.array_equal(F[hits[0]],np.arange(29)))
counts=np.ones((29,29))
for i in solved:
 s=decode(i);np.add.at(counts,(s[:-1],s[1:]),1)
log=np.log(counts/counts.sum(1,keepdims=True)); W=np.array([[1 if j in k else -1 for j in range(6)] for k in combinations(range(6),3)]); order=list(permutations(range(3))); w=np.array([-1,1,-1,1,-1,1]);
def sc(v):return log[v[...,:-1],v[...,1:]].mean(-1)
def test(x):
 y=np.concatenate([(W@x)%29,(W@gp[x])%29]).reshape(40,7,3,13)
 out=np.stack([sc(y.transpose((0,)+tuple(k+1 for k in o)).reshape(40,273)) for o in order]); rev=np.stack([sc(y.transpose((0,)+tuple(k+1 for k in o)).reshape(40,273)[:,::-1]) for o in order]); return np.stack([out,rev])
Y=(w@gp[X])%29; obs=test(X); idx=np.unravel_index(obs.argmax(),obs.shape); print('fixed superposition checksum mod29',Y.sum()%29,'integer alternating prime sums',w@gp[X].sum(1)); print('axis orders fixed',[(tuple((7,3,13)[k] for k in o),float(obs[0,i,34]),float(obs[1,i,34])) for i,o in enumerate(order)]); print('best all axes',idx,obs[idx],'solved range',min(sc(decode(i)) for i in solved),max(sc(decode(i)) for i in solved));
rng=np.random.default_rng(20261209); Bn=999; ge=np.zeros(2,int)
for _ in range(Bn):
 x=X.copy()
 for i in range(6):
  j=np.flatnonzero(X[i]!=0);x[i,j]=rng.permutation(X[i,j])
 v=test(x);ge += [v.max()>=obs.max(),v[:,0,:].max()>=obs[:,0,:].max()]
print('axis null full search vs original order',ge.tolist(), '/',Bn,flush=True)
# Exact finite-prime check for one-dimensional system.
from sympy.polys.matrices import DomainMatrix
mat=DomainMatrix.from_Matrix(sp.Matrix(np.array(sets[3][1]))).to_field(); v=mat.nullspace().to_Matrix()[0,:]; v=v/v[0]; pset=set(map(int,gp)); hits=[]
for p in gp:
 candidate=sp.Matrix([int(gp[j])+(int(p)-int(gp[0]))*v[j] for j in range(29)])
 if all(x in pset for x in candidate) and len(set(candidate))==29: hits.append(list(candidate))
print('rank28 exact discrete solutions',len(hits),'identity',hits==[list(map(int,gp))], 'kernel has all nonzero entries',all(x!=0 for x in v))
# Show collision of prime-residue mapping, relevant to superposition.
from collections import defaultdict
res=defaultdict(list)
for j,p in enumerate(gp):res[int(p%29)].append(int(p))
print('prime residue collision groups',{k:v for k,v in res.items() if len(v)>1},'distinct residues',len(res))
