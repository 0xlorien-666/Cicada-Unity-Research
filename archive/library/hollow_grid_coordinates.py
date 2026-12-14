import numpy as np
from pathlib import Path
exec(Path('/mnt/data/hollow_mask_reconstruction.py').read_text().split('def rank')[0])
G=b.reshape(16,16)%29
# rref and nullspace

def rref(A):
 A=A.copy()%29;n,m=A.shape;row=0;piv=[]
 for j in range(m):
  ix=np.flatnonzero(A[row:,j]);
  if not len(ix):continue
  i=row+ix[0];A[[row,i]]=A[[i,row]];A[row]=A[row]*pow(int(A[row,j]),-1,29)%29
  f=A[:,j].copy();f[row]=0;A=(A-f[:,None]*A[row])%29;piv.append(j);row+=1
  if row==n:break
 return A,piv

def null(A):
 R,piv=rref(A);free=[i for i in range(A.shape[1]) if i not in piv];V=[]
 for f in free:
  v=np.zeros(A.shape[1],int);v[f]=1;v[piv]=-R[:len(piv),f]%29;V.append(v)
 return np.array(V)

def rank(A):return len(rref(A)[1])
GI,piv=rref(np.c_[G,np.eye(16,dtype=int)]);GI=GI[:,16:];assert np.array_equal(G@GI%29,np.eye(16,dtype=int))
C=z@GI%29;print('coordinates in grid basis\n',C)
print('ranks',rank(C[:,:8]),rank(C[:,8:]),'zero entries',np.count_nonzero(C==0));
v=null(C[:,:8].T)[0];full=v@C%29;print('unique shared direction coefficient',v,'coordinates',full,'weights',np.count_nonzero(v),np.count_nonzero(full))
assert np.all(full[:8]==0);assert np.array_equal(v@z%29,full@G%29)
# 4 core orientations, 2 halves, count whether any dimension loss; same family on within-row randomized controls.
def stats(q):
 ranks=[]
 for flip in range(4):
  c=q[::(-1 if flip&1 else 1),::(-1 if flip&2 else 1)]@GI%29
  ranks.extend([rank(c[:,:8]),rank(c[:,8:])])
 return min(ranks),sum(i<8 for i in ranks),ranks
obs=stats(z);print('observed ranks across 4 flips',obs)
rng=np.random.default_rng(2916);N=2000;out=[]
for _ in range(N):out.append(stats(np.array([rng.permutation(row) for row in z]))[:2])
out=np.array(out);print('family min rank tail',np.count_nonzero(out[:,0]<=obs[0]),N,'rank deficiency count tail',np.count_nonzero(out[:,1]>=obs[1]),N)
