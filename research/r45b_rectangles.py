"""R45b: exact location/amplitude of two-dimensional alternating rectangle errors."""
import sys,itertools,hashlib
from pathlib import Path
import numpy as np
import sympy as sp
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
SQUARES=[np.array([[int(t)for t in l.split()]for l in q.splitlines()],dtype=np.int64)for q in raw.decode().strip().replace('\r','').split('\n\n')]
def rank29(a):
    a=np.array(a,dtype=np.int64,copy=True)%29
    r=0
    for c in range(a.shape[1]):
        nz=np.flatnonzero(a[r:,c])
        if not len(nz):continue
        i=r+nz[0];a[[r,i]]=a[[i,r]];a[r]=a[r]*pow(int(a[r,c]),-1,29)%29
        a[r+1:]=(a[r+1:]-a[r+1:,c,None]*a[r])%29;r+=1
        if r==a.shape[0]:break
    return r
def checks(A):return [*A.sum(1),*A.sum(0),A.trace(),np.fliplr(A).trace()]
def rect(n,a,b):
    m=n//2;R=np.zeros((n,n),dtype=np.int64)
    for i in [-1,1]:
        for j in [-1,1]:R[m+i*a,m+j*b]=i*j
    return R
def moment(A,a,b):
    z=np.arange(len(A))-len(A)//2;return int(np.sum(A*z[:,None]**a*z[None,:]**b))
orders=[(1,1),(3,1),(1,3),(3,3),(5,1),(1,5)]
def sig(A):return np.array([moment(A,*p)for p in orders],dtype=np.int64)
def decode(s,n,mod=None,k=3):
    w,u,v,*_=map(int,s)
    if mod:
        w%=mod
        if w==0:return None
        aa=u*pow(w,-1,mod)%mod;bb=v*pow(w,-1,mod)%mod
        a=[i for i in range(1,n//2+1) if i*i%mod==aa];b=[i for i in range(1,n//2+1)if i*i%mod==bb]
    else:
        if not w or u%w or v%w:return None
        a=[i for i in range(1,n//2+1)if i*i==u//w];b=[i for i in range(1,n//2+1)if i*i==v//w]
    if len(a)!=1 or len(b)!=1 or a[0]==b[0]:return None
    a,b=a[0],b[0];d=4*a*b
    if mod:amp=w*pow(d,-1,mod)%mod
    else:
        if w%d:return None
        amp=w//d
    R=rect(n,a,b)*amp;error=sig(R)[:k]-s[:k]
    if not np.all(error%(mod)==0 if mod else error==0):return None
    return a,b,amp
def modmat_inv(A):
    M=np.array(A,dtype=np.int64)%29;n=len(M);M=np.concatenate([M,np.eye(n,dtype=np.int64)],axis=1)
    for j in range(n):
        p=np.flatnonzero(M[j:,j])[0]+j;M[[j,p]]=M[[p,j]];M[j]=M[j]*pow(int(M[j,j]),-1,29)%29
        for i in range(n):
            if i!=j:M[i]=(M[i]-M[i,j]*M[j])%29
    assert np.array_equal(M[:,:n],np.eye(n,dtype=int));return M[:,n:]
for n in (5,7):
    m=n//2
    oo=[rect(n,a,b)for a in range(1,m+1)for b in range(1,m+1)]
    ee=[]
    for a in range(m+1):
        for b in range(m+1):
            A=np.zeros((n,n),int)
            for r in {m+a,m-a}:
                for c in {m+b,m-b}:A[r,c]=1
            ee.append(A)
    Hoo=np.array([checks(A)for A in oo]).T;Hee=np.array([checks(A)for A in ee]).T
    print('parity geometry',n,'oo dim',len(oo)-rank29(Hoo),'ee dim',len(ee)-rank29(Hee),'Q ranks',sp.Matrix(Hoo).rank(),sp.Matrix(Hee).rank())
    pairs=[(a,b)for a in range(1,m+1)for b in range(1,m+1)if a!=b]
    rects=[rect(n,a,b)for a,b in pairs];supports=[frozenset(np.flatnonzero(R.ravel()))for R in rects]
    expected=[set(),set(),set(),set()]
    for i,j in itertools.combinations(range(len(pairs)),2):
        u=supports[i]|supports[j];expected[0].add(u)
        if pairs[i][1]==pairs[j][1]:expected[1].add(u);expected[2].add(u)
    B=[]
    for k in range((n*n+1)//2-1): # only full paired orbit supports have even weight8
        v=np.zeros(n*n,int);v[k]=v[-1-k]=1;B.append(v.reshape(n,n))
    B=np.array(B);H=np.array([checks(A)for A in B]).T
    M=np.array([[moment(A,a,b)for A in B]for a,b in [(1,1),(1,3),(2,2),(3,1)]])
    got=[set()for _ in range(4)]
    for ids in itertools.combinations(range(len(B)),4):
        v=H[:,ids]
        if rank29(v)==4:continue
        u=frozenset(np.flatnonzero(B[list(ids)].sum(0).ravel()))
        for k in range(4):
            vv=np.vstack([v,M[:k+1,ids]])
            if rank29(vv)==4:break
            got[k].add(u)
    assert got==expected;print('all exact weight8 supports unions of two offdiag rectangles',n,[len(s)for s in got])
    totals=[0,0,0];all_cases=zero=0
    Z=np.array([[a**(2*k+1)for a in range(1,m+1)]for k in range(m)],dtype=np.int64);Zi=modmat_inv(Z)
    # Invert every planted arbitrary two-rectangle syndrome on the same moment grid.
    Mgrid=[np.array([[moment(R,2*u+1,2*v+1)for v in range(m)]for u in range(m)])for R in rects]
    S=[sig(R)for R in rects]
    for i,j in itertools.combinations(range(len(pairs)),2):
        for d1 in range(1,29):
            for d2 in range(1,29):
                s=(d1*S[i]+d2*S[j])%29;all_cases+=1;zero+=int(s[0]==0)
                for it,k in enumerate([3,4,6]):
                    totals[it]+=int(decode(s,n,29,k) is not None)
                M=d1*Mgrid[i]+d2*Mgrid[j]
                W=Zi@M@Zi.T*22%29
                B2=np.zeros((m,m),int);a,b=pairs[i];B2[a-1,b-1]=d1;a,b=pairs[j];B2[a-1,b-1]=d2
                assert np.array_equal(W,B2)
                # three exact covariance/variance identities, with field weights
                a,b=pairs[i];c,d=pairs[j];w1=4*a*b*d1;w2=4*c*d*d2
                assert (s[0]*s[3]-s[1]*s[2]-w1*w2*(a*a-c*c)*(b*b-d*d))%29==0
                assert (s[0]*s[4]-s[1]*s[1]-w1*w2*(a*a-c*c)**2)%29==0
                assert (s[0]*s[5]-s[2]*s[2]-w1*w2*(b*b-d*d)**2)%29==0
    print('two rectangles',n,'total',all_cases,'zero M11',zero,'false single with 3/4/6 moments',totals,'full moment grid inversion',all_cases)
    assert totals[2]==0
for name,A in zip(['instruction','audio','wisdom'],SQUARES):
    n=len(A);m=n//2;S0=sig(A);cnt=ctq=0
    for a,b in itertools.permutations(range(1,m+1),2):
        R=rect(n,a,b)
        for d in range(1,29):
            y=(A+d*R)%29;s=(sig(y)-S0)%29;got=decode(s,n,29,3);assert got==(a,b,d)
            assert np.array_equal((y-rect(n,got[0],got[1])*got[2])%29,A%29);cnt+=1
        for d in [-7,-1,1,7]:
            y=A+d*R;s=sig(y)-S0;assert decode(s,n,None,3)==(a,b,d);ctq+=1
    # Authentic odd-odd channel. W at positive coords; Q inversion uses exact rationals.
    O=sp.Matrix(A-A[::-1,:]-A[:,::-1]+A[::-1,::-1])/4
    Z=sp.Matrix(m,m,lambda u,a:(a+1)**(2*u+1));M=sp.Matrix(m,m,lambda u,v:moment(A,2*int(u)+1,2*int(v)+1))
    W=Z.inv()*M*Z.T.inv()/4;assert W==O[m+1:,m+1:]
    Zi=modmat_inv(np.array(Z,dtype=np.int64));Wm=Zi@np.array(M,dtype=np.int64)@Zi.T*22%29
    assert np.array_equal(Wm,np.array(W.applyfunc(lambda q:int(q.p)*pow(int(q.q),-1,29)%29),int))
    print('source',name,'single unknown rectangle exact GF29/Q',cnt,ctq,'odd-odd coefficients Q',list(W),'GF29',Wm.tolist())
