"""R45: exact half-turn magic-square syndrome, mixed moments, and p15 gate."""
import sys,math,itertools,hashlib
from pathlib import Path
import numpy as np
import sympy as sp
raw=Path(sys.argv[1]).read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
SQUARES=[np.array([[int(t)for t in l.split()]for l in q.splitlines()],dtype=np.int64)for q in raw.decode().strip().replace('\r','').split('\n\n')]
def basis(n):
    out=[]
    for k in range((n*n+1)//2):
        a=np.zeros(n*n,np.int64);a[k]=a[-1-k]=1;out.append(a.reshape(n,n))
    return np.array(out)
def chk(a):return [*a.sum(1),*a.sum(0),a.trace(),np.fliplr(a).trace()]
def rank29(a):
    a=np.array(a,dtype=np.int64,copy=True)%29
    if not a.size:return 0
    # pivot on columns; eliminate each pivot using vectorized row multiples
    r=0
    for c in range(a.shape[1]):
        nz=np.flatnonzero(a[r:,c])
        if not len(nz):continue
        i=r+nz[0];a[[r,i]]=a[[i,r]];a[r]=a[r]*pow(int(a[r,c]),-1,29)%29
        a[r+1:]=(a[r+1:]-a[r+1:,c,None]*a[r])%29
        r+=1
        if r==a.shape[0]:break
    return r
def geometry(n):
    B=basis(n);H=np.array([chk(a)for a in B],dtype=np.int64).T
    z=np.arange(n)-n//2
    ps=sorted([(a,b)for a in range(1,n)for b in range(1,n)if (a+b)%2==0],key=lambda t:(sum(t),*t))
    M=np.array([np.sum(B*(z[:,None]**a*z[None,:]**b),axis=(1,2))for a,b in ps])
    selected=[];idx=[];N=H.copy();r=rank29(N)
    for i,(a,b)in enumerate(ps):
        t=np.vstack([N,M[i]])
        q=rank29(t)
        if q>r:
            selected.append(M[i]);idx.append((a,b));N=t;r=q
    assert r==len(B);assert sp.Matrix(N).rank()==len(B)
    print('geometry',n,'base rank GF/Q',rank29(H),sp.Matrix(H).rank(),'moment rank additions',idx)
    selected=np.array(selected)
    return B,H,selected,idx
def support_audit(n,B,H,M):
    # Every orbit support of cell weight <=8; base rank first. If full mod29, exact Q full.
    # For mod29-deficient supports, Q rank is evaluated; no need to test rank of super-code for full-rank base.
    matrices=[np.vstack([H,M[:k]])for k in range(5)]
    bad=np.zeros((5,9,2),int);total=np.zeros(9,int);witness={}
    for cnt in range(1,5): # max 4 orbits (four pairs, or three pairs + center)
        for e in itertools.combinations(range(len(B)),cnt):
            w=int(B[list(e)].sum())
            if w>8:continue
            total[w]+=1
            for k,N in enumerate(matrices):
                T=N[:,list(e)]
                if rank29(T)==cnt:break
                bad[k,w,0]+=1
                q=sp.Matrix(T)
                ns=q.nullspace()
                if ns:
                    bad[k,w,1]+=1
                    v=ns[0];a=np.sum(np.array([int(co*sp.ilcm(*[z.q for z in v]))for co in v],int)[:,None,None]*B[list(e)],axis=0)
                    if (k,'Q') not in witness or np.count_nonzero(a)<np.count_nonzero(witness[(k,'Q')]):witness[(k,'Q')]=a
                if (k,'GF') not in witness:witness[(k,'GF')]=(w,e)
    print('supports examined by cell weight',n,total.tolist())
    for k in range(5):
        print('code',n,'appended',k,'ambiguous supports GF29',bad[k,:,0].tolist(),'Q',bad[k,:,1].tolist())
        for j,field in enumerate(['GF','Q']):
            counts=bad[k,:,j];print('min weight',n,k,field,next((w for w in range(1,9)if counts[w]),'>8'))
        if (k,'Q') in witness:
            a=witness[(k,'Q')];assert np.all(matrices[k]@a.ravel()[:len(B)]==0);print('integer witness support/value',n,k,[(i//n,i%n,int(x))for i,x in enumerate(a.ravel())if x])
    return bad
geom={}
for n in [5,7]:
    geom[n]=geometry(n);support_audit(n,*geom[n][:3])
audio_vec=None
for name,A in zip(['instruction','audio','wisdom'],SQUARES):
    n=len(A);B,H,M,idx=geom[n];S=int(A.sum(1)[0]);assert all(s==S for s in chk(A));assert np.array_equal(A,A[::-1,::-1])
    v=A.ravel()[:len(B)];b=H@v;t=M@v
    N=np.vstack([H,M]);recon,params=sp.Matrix(N).gauss_jordan_solve(sp.Matrix(np.r_[b,t]));assert len(params)==0 and np.array_equal(np.array(recon,dtype=np.int64).ravel(),v)
    print('artifact',name,'S',S,'moment vector',t.tolist(),'reconstruct exact',n*n)
    if n==7:audio_vec=t.copy()
    cnt=0
    coord=np.arange(n)-n//2
    for i,j in itertools.permutations(range(1,n//2+1),2):
        r1,r2=n//2-i,n//2+i;c1,c2=n//2-j,n//2+j
        for delta in (-1,1,-7,7,29):
            x=A.copy()
            for r,c,d in [(r1,c1,delta),(r1,c2,-delta),(r2,c1,-delta),(r2,c2,delta)]:x[r,c]+=d
            assert chk(x)==chk(A) and np.array_equal(x,x[::-1,::-1])
            K=coord[:,None]*coord[None,:];e=int(np.sum((x-A)*K));den=(r1-r2)*(c1-c2)
            assert e%den==0 and e//den==delta
            assert e*pow(den,-1,29)%29==delta%29
            y=x.copy();y[r1,c1]-=e//den;y[r1,c2]+=e//den;y[r2,c1]+=e//den;y[r2,c2]-=e//den
            assert np.array_equal(A,y);cnt+=1
    print('artifact',name,'rectangle plants exact',cnt)
# p15 comparison: fixed independent moments only, finite family
G=np.array([[3258,3222,3152,3038],[3278,3299,3298,2838],[3288,3294,3296,2472],[4516,1206,708,1820]])
F=np.array([0,1,2,3,5,8,13,21,34,55,89,144,233,377,610,987])
P=np.array([int(sp.prime(int(k)+1))for k in F]);r=np.array([int(np.flatnonzero(abs(3301-P)==g)[0])for g in G.ravel()]).reshape(4,4)
V=np.array([G,3301-P[r],P[r],r,F[r]+1]);assert len(audio_vec)==16
Y=audio_vec%29
def matches(v):
    d=np.array([np.rot90(b,k,axes=(-2,-1))for b in [v,v[:,:,::-1]]for k in range(4)]).transpose(1,0,2,3).reshape(40,16)
    a=(d[:,None,:]*np.arange(1,29)[None,:,None])%29
    delta=(a.reshape(-1,16)-Y)%29
    h=np.bincount((delta+29*np.arange(len(delta))[:,None]).ravel(),minlength=29*len(delta)).reshape(40,28,29)
    return h
h=matches(V);m=int(h.max());idx=np.unravel_index(h.argmax(),h.shape)
print('p15 moment register', 'candidates',40*28*29,'best',m,'rep',idx[0]//8,'D4',idx[0]%8,'scale',idx[1]+1,'offset',idx[2],'identity best',h[:,0,0].max())
rng=np.random.default_rng(4500);null=np.array([matches(V.reshape(5,16)[:,rng.permutation(16)].reshape(5,4,4)).max()for _ in range(2000)])
print('p15 null >=',int(sum(null>=m)),'/2000; median/95/max',np.quantile(null,[.5,.95,1]).tolist())
v=V.copy();v[0]=Y.reshape(4,4);assert matches(v).max()==16;print('p15 plant',16)
