"""R44 constrained magic-square compression and original 4x4 source register comparison."""
import sys,hashlib
from pathlib import Path
import numpy as np
import sympy as sp
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
sq=[np.array([[int(t)for t in l.split()]for l in q.splitlines()])for q in raw.decode().strip().replace('\r','').split('\n\n')];names=['instruction','audio','wisdom']
def orbit_basis(n):
    reps=[];B=[]
    for k in range((n*n+1)//2):
        a=np.zeros(n*n,dtype=int);a[k]=a[n*n-1-k]=1;B.append(a.reshape(n,n));reps.append(divmod(k,n))
    return reps,B
def rank29(M):
    a=np.array(M.applyfunc(lambda q:int(q.p)*pow(int(q.q),-1,29)%29),dtype=int)
    row=0;piv=[]
    for c in range(a.shape[1]):
        ix=np.flatnonzero(a[row:,c])
        if not len(ix):continue
        r=row+ix[0];a[[r,row]]=a[[row,r]];a[row]=a[row]*pow(int(a[row,c]),-1,29)%29
        for i in range(a.shape[0]):
            if i!=row:a[i]=(a[i]-a[i,c]*a[row])%29
        piv.append(c);row+=1
        if row==a.shape[0]:break
    return a,piv
def constraints(a):
    return list(a.sum(1))+list(a.sum(0))+[a.trace(),np.fliplr(a).trace()]
def solve(H,b,values):
    rr,piv=H.rref();free=[i for i in range(H.cols)if i not in piv]
    E=sp.zeros(len(free),H.cols)
    for i,j in enumerate(free):E[i,j]=1
    K=H.col_join(E);rhs=sp.Matrix(b).col_join(sp.Matrix([values[j]for j in free]))
    sol,params=K.gauss_jordan_solve(rhs);assert not params
    # independently reconstruct modulo 29 with same exact free choices.
    mat=K.row_join(rhs);mod,mp=rank29(mat)
    assert len(mp)==K.cols and mp==list(range(K.cols))
    assert np.array_equal(mod[:K.cols,-1],np.array(sol.applyfunc(lambda q:int(q.p)*pow(int(q.q),-1,29)%29),int).ravel())
    return list(sol),free,len(piv),len(rank29(H)[1])
audio=[];d5=[]
for name,A in zip(names,sq):
    n=len(A);S=int(A.sum(1)[0]);assert all(x==S for x in constraints(A)) and np.array_equal(A,A[::-1,::-1])
    reps,B=orbit_basis(n);H=sp.Matrix(np.array([constraints(b)for b in B]).T)
    vals=[int(A[r,c])for r,c in reps];sol,free,r,mr=solve(H,[S]*(2*n+2),vals)
    rec=sum((int(v)*b for v,b in zip(sol,B)),np.zeros_like(A));assert np.array_equal(rec,A)
    print(name,'size',n,'S',S,'cell orbits',len(reps),'constraint rank Q/GF29',r,mr,'free cells',len(free),'withheld correct',n*n-len(free),'free addresses',[reps[k]for k in free])
    D=np.diff(np.diff(A,axis=0),axis=1);assert np.array_equal(D,D[::-1,::-1]);m=n-1
    L=sp.Matrix(n,m,lambda i,k:(1 if i>k else 0)-sp.Rational(n-1-k,n))
    reps2,B2=orbit_basis(m)
    I=[L*sp.Matrix(b)*L.T for b in B2]
    Hd=sp.Matrix([[sp.trace(a)for a in I],[sum(a[i,n-1-i]for i in range(n))for a in I]])
    v=[int(D[r,c])for r,c in reps2];ds,fd,rd,mrd=solve(Hd,[0,0],v)
    Drec=sum((int(w)*b for w,b in zip(ds,B2)),np.zeros_like(D));ar=L*sp.Matrix(Drec)*L.T+sp.ones(n)*sp.Rational(S,n)
    assert ar==sp.Matrix(A)
    print(name,'mixed sheet',D.shape,'orbits',len(reps2),'diagonal rank Q/GF29',rd,mrd,'free',len(fd),'integrated exact',n*n,'free derivative addresses',[reps2[k]for k in fd])
    print(name,'free values cells', [vals[k]for k in free],'derivative',[v[k]for k in fd])
    if n==7:audio=[np.array([vals[k]for k in free]),np.array([v[k]for k in fd])]
    else:d5.append(D.ravel())
# Fixed p15 original published grid from prior independent transcription.
G=np.array([[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]])
F=np.array([0,1,2,3,5,8,13,21,34,55,89,144,233,377,610,987])
P=np.array([int(sp.prime(int(k)+1))for k in F]);rank=np.array([int(np.flatnonzero(abs(3301-P)==g)[0])for g in G.ravel()]).reshape(4,4)
assert len(set(rank.ravel()))==16 and rank[1,1]==0
V=np.array([G,3301-P[rank],P[rank],rank,F[rank]+1])
labels=['printed gap','signed gap','prime','rank','Fib ordinal']
print('p15 rank layout',rank.tolist())
print('p15 halfturn symmetry violations per representation (ordered cells, mod29)',np.sum((V-V[:,::-1,::-1])%29!=0,axis=(1,2)).tolist())
def d4(a):
    return np.array([np.rot90(b,k,axes=(-2,-1))for b in [a,a[:,:,::-1]]for k in range(4)]).transpose(1,0,2,3).reshape(40,16)
targets=np.array(audio+d5)%29
def matches(v):
    arr=d4(v)%29; a=(arr[:,None,:]*np.arange(1,29)[None,:,None])%29
    a=a.reshape(-1,16)
    delta=(a[None,:,:]-targets[:,None,:])%29
    delta=delta.reshape(-1,16)
    h=np.bincount((delta+29*np.arange(len(delta))[:,None]).ravel(),minlength=29*len(delta)).reshape(4,40,28,29)
    return h
h=matches(V);best=[int(h[i:i+2].max())for i in [0,2]]
for i in [0,2]:
    idx=np.unravel_index(h[i:i+2].argmax(),h[i:i+2].shape)
    print('family',i,'candidates',2*40*28*29,'best',int(h[i+idx[0],idx[1],idx[2],idx[3]]),'target',i+idx[0],'p15',labels[idx[1]//8],'D4',idx[1]%8,'scale',idx[2]+1,'offset',idx[3])
print('identity affine=1 offset0 max by target',h[:,:,0,0].max(1).tolist())
rng=np.random.default_rng(4400);null=[]
for j in range(2000):
    vv=V.reshape(5,16)[:,rng.permutation(16)].reshape(5,4,4);hh=matches(vv);null.append([hh[:2].max(),hh[2:].max()])
null=np.array(null)
print('null >= by family',np.sum(null>=best,axis=0).tolist(),'/2000','median/95/max',np.quantile(null,[.5,.95,1],axis=0).tolist())
for i in range(4):
    v=V.copy();v[0]=targets[i].reshape(4,4)
    assert matches(v)[i].max()==16
print('plant exact each target 16/16')
