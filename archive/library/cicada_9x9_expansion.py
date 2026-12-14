import itertools as it, numpy as np, sympy as s, random
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
C=np.array([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]])
G=np.array([[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]])
Q=np.array([[43,79,149,263],[23,2,3,463],[13,7,5,829],[7817,4507,2593,1481]])
P=np.vectorize(lambda x:int(s.primepi(int(x))))(Q)
def expand(M,X):
 n=len(M); k=n-1; N=np.zeros((2*n-1,2*n-1),int); N[:n,:n]=M; N[-n:,-n:]=M[::-1,::-1]; N[:k,n:]=X;N[n:,:k]=X[::-1,::-1];N[k,n:]=M[k,:k][::-1];N[n:,k]=M[:k,k][::-1];return N

def magic(M,K):return np.all(M.sum(0)==K) and np.all(M.sum(1)==K) and np.trace(M)==K and np.trace(np.fliplr(M))==K

def base(R):
 q,r=divmod(R,4); X=np.full((4,4),q); # permutation with exactly one anti-diagonal hit
 for i,j in enumerate([3,0,2,1]):X[i,j]+=r
 assert np.all(X.sum(0)==R) and np.all(X.sum(1)==R) and np.trace(np.fliplr(X))==R
 return X
# rank-one generator basis; reverse columns to turn anti-diagonal into trace
V=[s.Matrix(v) for v in it.product([-1,0,1],repeat=4) if sum(v)==0 and any(v) and next(x for x in v if x)>0]
L=[(u,v,u*v.T) for u in V for v in V if u.dot(v)==0]
H=s.Matrix.hstack(*[s.Matrix(list(m)) for _,_,m in L]); print('rank-one generator pool',len(L),'rank',H.rank(),'Smith',list(smith_normal_form(H,domain=ZZ).diagonal()))
coords=[(i,j) for i in range(3) for j in range(3) if (i,j)!=(0,1)]
D=np.array([[int(m[i,j]) for u,v,m in L] for i,j in coords]); rng=random.Random(3301)
for _ in range(10000):
 ids=rng.sample(range(len(L)),8)
 if abs(round(np.linalg.det(D[:,ids])))==1:
  assert abs(s.Matrix(D[:,ids]).det())==1;break
else:raise RuntimeError('basis not found')
print('integer basis')
for idx in ids:
 u,v,_=L[idx]; print(list(u),list(v)[::-1])
for M,K in [(A,1033),(B,3301)]:
 R=K-int(M[-1,-1]); T=K+R; X=base(R); N=expand(M,X);assert magic(N,T) and np.array_equal(N,N[::-1,::-1]);print('source',K,'R',R,'new magic',T,'tile\n',X,'\nexpanded\n',N)
 # use eight printed grid values as arbitrary coefficients, centered residues to control sizes
 coeff=(G.ravel()[:8]+14)%29-14
 Z=X.copy()
 for i,c in zip(ids,coeff):Z+=int(c)*np.array(L[i][2],int)[:,::-1]
 assert magic(expand(M,Z),T);print('example grid coefficients (not authenticated)',coeff,'min',Z.min(),'tile\n',Z)
# direct tiles, all distinct D4 orientations, raw, mod29, prime counting, phi, modR, signed / sums of folded quadrants
orients=lambda M:[np.rot90(X,k) for X in (M,np.fliplr(M)) for k in range(4)]
phi=np.vectorize(lambda x:int(s.totient(abs(int(x)))) if x else 0); pi=np.vectorize(lambda x:int(s.primepi(abs(int(x)))))
F=C[:4,:4]; J=C[:4,3:][:,::-1]
src={'LP2 printed':G,'LP2 primes':Q,'LP2 indices':P,'LP2 prime totient':Q-1,'audio A':F,'audio B':J,'audio sum':F+J,'audio diff':F-J}
for R in [761,882,2867,2335]:
 checks=0; exact=[]; balanced=[]; modular=[]
 for name,Z in src.items():
  for op,f in [('raw',lambda x:x),('phi',phi),('pi',pi),('mod29',lambda x:x%29),('modR',lambda x:x%R)]:
   for k,Y in enumerate(orients(f(Z))):
    checks+=1; sums=np.r_[Y.sum(0),Y.sum(1),np.trace(np.fliplr(Y))]
    if np.all(sums==R):exact.append((name,op,k))
    if np.all(sums==sums[0]):balanced.append((name,op,k))
    if np.all((sums-R)%29==0):modular.append((name,op,k))
 print('direct tiles',R,'tests',checks,'exact',exact,'affine-capable',balanced,'mod29',modular)
# restricted inventory: enumerate row multiset combinations from the seed's own distinct values
for M,K in [(A,1033),(B,3301)]:
 vals=sorted(set(M.ravel().tolist()))
 for corner in sorted(set([M[0,0],M[0,-1]])):
  R=K-int(corner); multis=[t for t in it.combinations_with_replacement(vals,4) if sum(t)==R]; rows=sorted(set(t for z in multis for t in it.permutations(z)))
  print('inventory',K,'corner',corner,'R',R,'row multisets',multis,'ordered rows',len(rows))
  # pair meet-in-middle column complements; require anti-diagonal sum too
  lookup={}
  for a,b in it.product(rows,repeat=2):
   key=tuple(x+y for x,y in zip(a,b))+(a[1]+b[0],);lookup.setdefault(key,(a,b))
  found=None
  for a,b in it.product(rows,repeat=2):
   key=tuple(R-x-y for x,y in zip(a,b))+(R-a[3]-b[2],)
   if key in lookup:found=np.array([a,b,*lookup[key]]);break
  print('inventory completion',found)
  if found is not None:assert np.all(found.sum(0)==R) and np.all(found.sum(1)==R) and np.trace(np.fliplr(found))==R
# A canonical example of diagonal Latin arrangement; arbitrary choice, not a puzzle solution.
latin=np.array([[0,1,2,3],[2,3,0,1],[3,2,1,0],[1,0,3,2]])
for M,K in [(A,1033),(B,3301)]:
 vals=M[-1,:-1];R=K-M[-1,-1];tile=vals[latin]; N=expand(M,tile);assert magic(N,K+R) and magic(tile,R);print('Latin source row',vals,'tile\n',tile,'\n9x9\n',N)
# Enumerate all Latin squares of order 4, with first row free. Count anti-diagonal and both diagonal conditions.
perms=list(it.permutations(range(4))); nlat=na=nb=0
for rows in it.product(perms,repeat=4):
 if any(len(set(col))!=4 for col in zip(*rows)):continue
 nlat+=1
 if len({rows[i][3-i] for i in range(4)})==4:
  na+=1
  if len({rows[i][i] for i in range(4)})==4:nb+=1
print('Latin counts',nlat,na,nb)
# Test source matrices as 4-symbol address templates; mod4, row ranks and global ranks mod4.
spiral=[(1,1),(1,2),(2,2),(2,1),(2,0),(1,0),(0,0),(0,1),(0,2),(0,3),(1,3),(2,3),(3,3),(3,2),(3,1),(3,0)]
T=np.zeros((4,4),int)
for k,(i,j) in enumerate(spiral):T[i,j]=k
src['LP2 spiral address']=T
count=0;hits=[]
for name,Z in src.items():
 for op,fn in [('mod4',lambda z:z%4),('phi mod4',lambda z:phi(z)%4),('pi mod4',lambda z:pi(z)%4),('row ranks',lambda z:np.argsort(np.argsort(z,axis=1),axis=1)),('global ranks mod4',lambda z:np.argsort(np.argsort(z.ravel())).reshape(4,4)%4)]:
  for i,Y in enumerate(orients(fn(Z))):
   count+=1
   if all(len(set(r))==4 for r in Y) and all(len(set(r))==4 for r in Y.T) and len(set(np.diag(np.fliplr(Y))))==4:hits.append((name,op,i))
print('Latin template tests',count,'hits',hits)
# Recursive completion using a binary Latin template of size 2**m.
# Multiplication by x in GF(2)[x]/(x**m+x+1) for m=2,3,4.
# This is a constructed example, not a recovered Cicada instruction.
for M,K in [(A,1033),(B,3301)]:
 N=M.copy(); T=K
 for m in [2,3,4]:
  n=2**m; mask=n-1; poly=n+3
  timesx=lambda i: ((i<<1)^ (poly if i&(n>>1) else 0))&mask
  lat=np.array([[timesx(i)^j for j in range(n)] for i in range(n)])
  assert all(len(set(x))==n for x in lat) and all(len(set(x))==n for x in lat.T)
  assert len(set(lat.diagonal()))==n and len(set(np.fliplr(lat).diagonal()))==n
  vals=N[-1,:-1]; X=vals[lat]; R=T-int(N[-1,-1]); assert magic(X,R)
  N=expand(N,X); T+=R; assert magic(N,T) and np.array_equal(N,N[::-1,::-1]); assert set(N.ravel())==set(M.ravel())
  print('recursive',K,'size',len(N),'magic',T,'distinct',len(set(N.ravel())))
  np.savetxt(f'/mnt/data/cicada_{K}_{len(N)}x{len(N)}.csv',N,fmt='%d',delimiter=',')
