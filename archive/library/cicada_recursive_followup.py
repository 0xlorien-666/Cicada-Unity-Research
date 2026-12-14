import numpy as np, itertools as it, sympy as s
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
C=np.array([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]])
G=np.array([[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]])
P=np.array([[14,22,35,56],[9,1,2,90],[6,4,3,145],[988,611,378,234]])
T=np.array([[6,7,8,9],[5,0,1,10],[4,3,2,11],[15,14,13,12]])
for M in [A,C,B]:
 n=len(M)//2; F=M[:n+1,:n+1]; X=M[:n,n+1:]; print('seed',M.sum(0)[0],len(M),'rows',F.sum(1),'cols',F.sum(0),'missing values',sorted(set(X.flat)-set(F.flat)), 'unique full',len(set(M.flat)))
# construct Latin square of order six using deterministic backtracking, first row identity, anti diagonal distinct
n=6; rows=[tuple(range(n))]; perms=list(it.permutations(range(n)))
def search(rows):
 i=len(rows)
 if i==n:return rows
 for r in perms:
  if any(r[j]==p[j] for p in rows for j in range(n)):continue
  if r[i] in {p[k] for k,p in enumerate(rows)}:continue
  if r[n-1-i] in {p[n-1-k] for k,p in enumerate(rows)}:continue
  res=search(rows+[r]);
  if res:return res
L=np.array(search(rows));print('Latin6',L)
def expand(M,L):
 n=len(M);k=n-1;N=np.zeros((2*n-1,2*n-1),int);N[:n,:n]=M;N[-n:,-n:]=M[::-1,::-1];N[:k,n:]=M[-1,:-1][L];N[n:,:k]=N[:k,n:][::-1,::-1];return N
# diagonally overlapping copies only cover center cross halves? missing center row/col filled by two copies yes.
N=expand(C,L);K=2066-7;print('13x13',K,np.unique(N.sum(0)),np.unique(N.sum(1)),np.trace(N),np.trace(np.fliplr(N)),np.array_equal(N,N[::-1,::-1]));print(N)
# unique balanced partitions of 16 addresses into 4 symbols via rank-two binary linear projections. Test 35 kernels.
par=np.array([[ (i&j).bit_count()%2 for j in range(16)] for i in range(16)])
ks={tuple(sorted([a,b,a^b])) for a in range(1,16) for b in range(a+1,16)}
LUT=np.array([2*par[a]+par[b] for a,b,c in sorted(ks)])
print('kernels',len(LUT))
Q=abs(3301-G);Q[-1,0]=7817
# real Q using primes from P
Q=np.vectorize(lambda x:int(s.prime(int(x))))(P)
for name,Z in [('spiral address',T),('printed',G),('prime index',P),('prime',Q),('prime minus one',Q-1),('audio fold',C[:4,:4]),('positive control',np.array([[0,1,2,3],[2,3,0,1],[3,2,1,0],[1,0,3,2]]))]:
 maps=LUT[0:,:][:,Z.ravel()%16].reshape(-1,4,4)
 row=np.all(np.sort(maps,axis=2)==np.arange(4),axis=(1,2));col=np.all(np.sort(maps,axis=1)==np.arange(4)[None,:,None],axis=(1,2));d1=np.all(np.sort(np.diagonal(maps,axis1=1,axis2=2),axis=1)==np.arange(4),axis=1);d2=np.all(np.sort(np.diagonal(maps[:,:,::-1],axis1=1,axis2=2),axis=1)==np.arange(4),axis=1)
 print(name,'latin',sum(row&col),'anti',sum(row&col&d2),'both',sum(row&col&d1&d2))
# spiral null control all random permutations, count success. 
rng=np.random.default_rng(3301);z=np.argsort(rng.random((10000,16)),axis=1);maps=LUT[:,z].reshape(35,-1,4,4); row=np.all(np.sort(maps,axis=3)==np.arange(4),axis=(2,3));col=np.all(np.sort(maps,axis=2)==np.arange(4)[None,None,:,None],axis=(2,3));d1=np.all(np.sort(np.diagonal(maps,axis1=2,axis2=3),axis=2)==np.arange(4),axis=2);d2=np.all(np.sort(np.diagonal(maps[:,:,:,::-1],axis1=2,axis2=3),axis=2)==np.arange(4),axis=2);print('random any',np.any(row&col,axis=0).sum(),np.any(row&col&d1&d2,axis=0).sum())
# Generate 25x25 and 49x49: direct products of diagonal Latin squares 3 and 4/8.
def gf_latin(m):
 n=2**m; p=n+3
 f=lambda i: ((i<<1)^(p if i&(n>>1) else 0))&(n-1)
 return np.array([[f(i)^j for j in range(n)] for i in range(n)])
def prod_latin(X,Y):return (X[:,None,:,None]*len(Y)+Y[None,:,None,:]).reshape(len(X)*len(Y),-1)
L3=np.array([[(i+j)%3 for j in range(3)] for i in range(3)]) # main diagonal distinct, anti not; need diagonal both for product? order3 no doubly diagonal Latin; only anti required. use i-j mod3.
L3=np.array([[(i-j)%3 for j in range(3)] for i in range(3)])
M=C.copy()
for lat in [L,prod_latin(L3,gf_latin(2)),prod_latin(L3,gf_latin(3))]:
 k=len(lat);assert k==len(M)-1
 assert all(len(set(r))==k for r in lat) and all(len(set(r))==k for r in lat.T) and len(set(np.diag(np.fliplr(lat))))==k
 M=expand(M,lat);K=7+1026*((len(M)-1)//6)
 assert np.all(M.sum(0)==K) and np.all(M.sum(1)==K) and np.trace(M)==K and np.trace(np.fliplr(M))==K and np.array_equal(M,M[::-1,::-1]);assert set(M.flat)==set(C.flat)
 print('audio expansion',len(M),K,'unique',len(set(M.flat)))
 np.savetxt(f'/mnt/data/cicada_audio_{len(M)}x{len(M)}.csv',M,fmt='%d',delimiter=',')
# ALL linear XOR maps across all bits in the inputs, up to relabeling.
# Each binary channel must have two ones in every row, column and anti diagonal.
row_masks=[sum(1<<(4*i+j) for j in range(4)) for i in range(4)]
col_masks=[sum(1<<(4*i+j) for i in range(4)) for j in range(4)]
diag=[sum(1<<(4*i+i) for i in range(4)),sum(1<<(4*i+3-i) for i in range(4))]
# Generate global binary channel space by span of bit planes.
def all_projections(Z):
 vals=list(map(int,Z.flat));bits=max(vals).bit_length(); span={0}
 for i in range(bits):
  p=sum(((x>>i)&1)<<j for j,x in enumerate(vals));span|={x^p for x in span}
 def count(masks):
  # quotient out complement labels on each individual channel
  balanced={x for x in span if all((x&m).bit_count()==2 for m in masks)}
  # pairs of balanced channels with balanced XOR: partition is invariant to changing basis and bit flips
  partitions=set()
  for x,y in it.combinations(sorted(balanced),2):
   if x^y in balanced:
    groups=tuple(sorted(sum(1<<i for i in range(16) if (((x>>i)&1)*2+((y>>i)&1))==v) for v in range(4)))
    partitions.add(groups)
  return len(balanced),len(partitions)
 return len(span),count(row_masks+col_masks+diag[1:]),count(row_masks+col_masks+diag)
for name,Z in [('spiral address',T),('printed',G),('prime index',P),('prime',Q),('prime minus one',Q-1),('audio fold',C[:4,:4]),('positive control',np.array([[0,1,2,3],[2,3,0,1],[3,2,1,0],[1,0,3,2]]))]:print('all bit projections',name,all_projections(Z))
# Find the exact partition and run a permutation control preserving the prime inventory.
span_map={}
for mask in range(1<<int(Q.max()).bit_length()):
 x=sum(((mask&int(v)).bit_count()%2)<<i for i,v in enumerate(Q.flat));span_map.setdefault(x,mask)
assert np.array_equal(abs(3301-Q),G)
allowed=[x for x in range(65536) if all((x&m).bit_count()==2 for m in row_masks+col_masks+diag)]
tri=[(x,y,x^y) for x,y in it.combinations(allowed,2) if y<x^y and x^y in allowed]
print('binary balanced patterns',len(allowed),'channel triples',len(tri))
for x,y,z in tri:
 if x in span_map and y in span_map and z in span_map:
  print('actual masks',span_map[x],span_map[y],'partition',np.array([2*((x>>i)&1)+((y>>i)&1) for i in range(16)]).reshape(4,4))
# vectorized permutations of allowed 16-bit patterns; test if transformed patterns lie in original span
rng=np.random.default_rng(3301);Nsim=10000
perm=np.argsort(rng.random((Nsim,16)),axis=1)
shifts=(1<<perm).astype(np.uint32)
lookup=np.zeros(65536,dtype=bool);lookup[list(span_map)]=True
planes=np.array([[(x>>i)&1 for i in range(16)] for x in allowed],dtype=np.uint32)
valid=lookup[shifts@planes.T];idx={x:i for i,x in enumerate(allowed)};hits=np.zeros(Nsim,dtype=bool)
for t in tri:hits|=valid[:,[idx[x] for x in t]].all(axis=1)
print('full-bit prime-shuffle controls',hits.sum(),Nsim)
