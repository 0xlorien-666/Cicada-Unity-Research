"""R38 exploratory invariants of the three archive squares."""
import numpy as np
import sympy as sp
from sympy.utilities.exceptions import SymPyDeprecationWarning
import warnings
warnings.filterwarnings("ignore", category=SymPyDeprecationWarning)
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
C=np.array([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]])
def nullspace(A):
    a=np.array(A,dtype=int)%29
    k=0
    piv=[]
    for j in range(a.shape[1]):
        u=np.flatnonzero(a[k:,j])
        if not len(u):continue
        t=k+u[0];a[[k,t]]=a[[t,k]]
        a[k]=a[k]*pow(int(a[k,j]),-1,29)%29
        f=a[:,j].copy();f[k]=0;a=(a-f[:,None]*a[k])%29
        k+=1;piv.append(j)
    free=np.setdiff1d(np.arange(a.shape[1]),piv)
    out=np.zeros((len(free),a.shape[1]),int);out[np.arange(len(free)),free]=1
    out[:,piv]=-a[:k,free].T%29
    assert np.all(np.asarray(A)@out.T%29==0)
    return out
def power(a,n):
    r=np.eye(a.shape[-1],dtype=int)
    while n:
        if n&1:r=r@a%29
        a=a@a%29;n//=2
    return r
def canon(v):
    u=np.flatnonzero(v%29)
    return v*pow(int(v[u[0]]%29),-1,29)%29 if len(u) else v
for name,a in zip(["Wisdom","Instruction","Audio"],[A,B,C]):
    ch=sp.factor_list(sp.Matrix(a).charpoly().as_expr(),modulus=29)
    assert all(power(a,840).ravel()==np.eye(a.shape[-1],dtype=int).ravel())
    order=840
    for d in sp.factorint(order):
        while order%d==0 and np.array_equal(power(a,order//d),np.eye(a.shape[-1],dtype=int)):order//=d
    print(name,ch,"order",order)
for mu in [8,18,24]:
    for left in [False,True]:
        a=A.T if left else A
        c=C.T if left else C
        u=nullspace(a-mu*np.eye(5,dtype=int))[0]
        v=nullspace(c-mu*np.eye(7,dtype=int))[0]
        print(mu,"left" if left else "right",canon(u),canon(v),"crop match",np.array_equal(canon(u),canon(v[1:-1])))
def samples(a,n,rng):
    m=len(a);cols=np.arange(m*m).reshape(m,m)
    fold=np.minimum(cols,cols[::-1,::-1])
    F=np.eye((m*m+1)//2,dtype=int)[fold]
    constraints=np.concatenate((F.sum(0),F.sum(1),np.array([F[np.arange(m),np.arange(m)].sum(0),F[np.arange(m),np.arange(m)[::-1]].sum(0)])))
    Z=nullspace(constraints)
    v=rng.integers(0,29,(n,len(Z)))@Z%29
    data=(a[None]+v[:,fold])%29
    print("affine free variables",m,len(Z))
    assert (data.sum(1)%29==a.sum(1)%29).all() and (data.sum(2)%29==a.sum(0)%29).all()
    assert (np.trace(data,axis1=1,axis2=2)%29==np.trace(a)%29).all()
    assert (np.trace(data[:,:,::-1],axis1=1,axis2=2)%29==np.trace(a[:,::-1])%29).all()
    assert np.array_equal(data,data[:,::-1,::-1])
    return data

def eigenflags(a):
    n,m,_=a.shape
    eye=np.eye(m,dtype=int)
    out=np.empty((n,29),bool)
    idx=np.arange(n)
    inverse=np.array([0]+[pow(i,-1,29) for i in range(1,29)])
    for e in range(29):
        b=(a-e*eye)%29
        singular=np.zeros(n,bool)
        for k in range(m):
            nz=b[:,k:,k]!=0
            singular|=~nz.any(1)
            p=k+nz.argmax(1)
            v=b[idx,p].copy()
            b[idx,p]=b[:,k]
            b[:,k]=v
            f=b[:,k+1:,k]*inverse[v[:,k],None]%29
            b[:,k+1:,k:]=(b[:,k+1:,k:]-f[:,:,None]*v[:,None,k:])%29
        out[:,e]=singular
    return out
real=[eigenflags(a[None])[0] for a in [A,B,C]]
print("eigenvalues", [np.flatnonzero(e).tolist() for e in real])
for name,mat in zip(["Wisdom","Instruction","Audio"],[A,B,C]):
    v=canon(nullspace(mat-24*np.eye(len(mat),dtype=int))[0])
    print("24 parity",name,v.tolist(),"even",np.array_equal(v,v[::-1]),"odd",np.array_equal(v,-v[::-1]%29))
rng=np.random.default_rng(3301);n=10000
aa,bb,cc=[samples(x,n,rng) for x in [A,B,C]]
a,b,c=[eigenflags(x) for x in [aa,bb,cc]]
common=a[:,24]&b[:,24]&c[:,24]
anycommon=(a&b&c).any(1)
pair=(a&c).sum(1)>=3
print("counts all24, A/C shared>=3, both",int(sum(common)),int(sum(pair)),int(sum(common&pair)),n)
print("retrospective any common, pair and any common",sum(anycommon),sum(pair&anycommon),n)
for name,mat,exponent in zip(["Wisdom","Instruction","Audio"],[aa,bb,cc],[28,56,280]):
    result=power(mat,exponent)
    print("power identity controls",name,exponent,np.all(result==np.eye(mat.shape[-1],dtype=int),axis=(1,2)).sum(),n)
