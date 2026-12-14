import numpy as np
from sympy import Matrix, factor, n_order, symbols, primerange
from collections import Counter
p=29
E=np.array([[19,25],[28,21]],dtype=np.int64)
O=np.array([[0,15],[14,8]],dtype=np.int64)
C=np.array([[4,9,4],[22,16,18],[1,27,11]],dtype=np.int64)
N=p**3-1

def power(M,n):
 r=np.eye(len(M),dtype=np.int64)
 while n:
  if n&1:r=r@M%p
  M=M@M%p;n//=2
 return r

def order(M):
 n=N
 assert np.array_equal(power(M,n),np.eye(len(M)))
 for f in (2,7,13,67):
  while n%f==0 and np.array_equal(power(M,n//f),np.eye(len(M))):n//=f
 return n

for name,M in [('E',E),('O',O),('C',C),('E tensor C',np.kron(E,C)%p),('O tensor C',np.kron(O,C)%p)]:
 print(name,'order',order(M))
print('C^871',power(C,871).tolist())
for a in (2,9,13,24,26):
 M=a*C%p
 print('scalar',a,'order',order(M),'871 power',power(M,871)[0,0])
# Actual nonzero vector orbit (not projectivized)
def orbit(M):
 v=np.array([1,0,0]); out=[]
 for i in range(order(M)):
  out.append(v.copy());v=M@v%p
 assert np.array_equal(v,[1,0,0]);assert len(set(map(tuple,out)))==len(out)
 return np.array(out)
V=orbit(26*C%p); W=orbit(C)
print('primitive lift orbit length',len(V),'raw C orbit',len(W),'unique nonzero vectors',len(set(map(tuple,V))))
print('C nonzero-vector cycles',N//len(W),'of length',len(W))
print('lift charpoly',factor(Matrix(26*C%p).charpoly().as_expr(),modulus=p))
triples=set(zip(V[:,0],np.roll(V[:,0],-1),np.roll(V[:,0],-2)))
print('consecutive triples',len(triples),'zero triple present',(0,0,0) in triples)
print('scalars producing full period',[a for a in range(1,p) if order(a*C%p)==N])
# Exact distribution of coordinate values and directed adjacent coordinate pairs
print('primitive coordinate distribution',sorted(Counter(V[:,0]).items()))
print('boundary marker count x=0',sum(V[:,0]==0))
# Calibrate readouts against known prime clock, all phases, both traversal directions.
key=(np.array(list(primerange(2,1000)))[:84]-1)%p
GP=np.array(list(primerange(2,110)))
all_best=0;train_best=0;test_scores=[];names=[];count=0
for label,m in [('C',C),('2C',2*C%p),('9C',9*C%p),('13C',13*C%p),('24C',24*C%p),('26C',26*C%p)]:
 v=orbit(m)
 for direction,u in [('forward',v),('backward',v[::-1])]:
  for j in range(4):
   x=u[:,j] if j<3 else u.sum(axis=1)%p
   for rep,seq in [('raw',x),('GP totient',(GP[x]-1)%p)]:
    ind=(np.arange(len(u))[:,None]+np.arange(84)[None,:])%len(u)
    match=seq[ind]==key
    tr=match[:,:42].sum(1);te=match[:,42:].sum(1)
    all_best=max(all_best,int((tr+te).max()));count+=len(u)
    k=int(tr.max())
    if k>train_best:train_best=k;test_scores=[];names=[]
    if k==train_best:
     ix=np.flatnonzero(tr==k);test_scores.extend(te[ix].tolist());names.extend((label,direction,j,rep,int(i)) for i in ix)
print('lift readouts',count,'best full',all_best,'best training',train_best,'heldout histogram',Counter(test_scores),'winners',names[:10])
# Linear spans of orbit coordinates, not a cryptographic proof.
print('full orbit x=0 counts by projective phase',np.unique(np.bincount(np.flatnonzero(V[:,0]==0)%871,minlength=871),return_counts=True))
