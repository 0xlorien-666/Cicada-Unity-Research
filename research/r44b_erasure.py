"""R44b geometric magic-square erasure/correction from known source totals."""
import sys,hashlib,itertools,math
from functools import lru_cache
from pathlib import Path
import numpy as np
import sympy as sp
raw=Path(sys.argv[1]).read_bytes();assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='0cff0a94f16a8603443619b6338def411c9f7bd5'
SQUARES=[np.array([[int(t)for t in l.split()]for l in q.splitlines()])for q in raw.decode().strip().replace('\r','').split('\n\n')]
def checks(a):return list(a.sum(1))+list(a.sum(0))+[a.trace(),np.fliplr(a).trace()]
def basis(n):
    b=[]
    for k in range((n*n+1)//2):
        a=np.zeros(n*n,int);a[k]=a[-1-k]=1;b.append(a.reshape(n,n))
    return b
def rank29(M):
    a=np.array(M.applyfunc(lambda q:int(q.p)*pow(int(q.q),-1,29)%29),int)
    r=0
    for c in range(a.shape[1]):
        ix=np.flatnonzero(a[r:,c])
        if not len(ix):continue
        a[[r,r+ix[0]]]=a[[r+ix[0],r]];a[r]=a[r]*pow(int(a[r,c]),-1,29)%29
        for i in range(len(a)):
            if i!=r:a[i]=(a[i]-a[i,c]*a[r])%29
        r+=1
        if r==len(a):break
    return r
for n in [5,7]:
    B=basis(n);H=sp.Matrix(np.array([checks(b)for b in B]).T)
    @lru_cache(None)
    def ranks(uu):
        if not uu:return 0,0
        m=H[:,list(uu)];return m.rank(),rank29(m)
    for k in range(1,5):
        bad=[0,0];examples=[]
        for E in itertools.combinations(range(n*n),k):
            e=set(E);u=tuple(i for i in E if i<=n*n-1-i and n*n-1-i in e)
            r1,r2=ranks(u)
            if r1<len(u):bad[0]+=1;examples.append(E)
            if r2<len(u):bad[1]+=1
        print('size',n,'erasures',k,'patterns',math.comb(n*n,k),'ambiguous Q/GF29',bad)
        if k==4:
            good=[]
            for e in examples:
                rows={i//n for i in e};cols={i%n for i in e}
                assert len(rows)==len(cols)==2 and set(e)=={i*n+j for i in rows for j in cols}
                assert all(i//n!=i%n and i//n+i%n!=n-1 for i in e)
                assert {n*n-1-i for i in e}==set(e)
                good.append([sorted(rows),sorted(cols)])
            print('all ambiguous support rectangles',good)
for name,A in zip(['instruction','audio','wisdom'],SQUARES):
    n=len(A);S=int(A.sum(1)[0]);B=basis(n);H=sp.Matrix(np.array([checks(b)for b in B]).T);assert checks(A)==[S]*(2*n+2)
    def recover(E):
        e=set(E);u=[i for i in range(len(B))if i in e and n*n-1-i in e]
        known=[i for i in range(len(B))if i not in u]
        values={i:int(A.ravel()[i if i not in e else n*n-1-i])for i in known}
        M=H[:,u];rhs=sp.Matrix([S]*(2*n+2))-H[:,known]*sp.Matrix([values[i]for i in known])
        r=M.rank();f=len(u)-r;fm=len(u)-rank29(M)
        if f==0:
            s,par=M.gauss_jordan_solve(rhs);assert not par
            for j,w in zip(u,s):values[j]=int(w)
            rec=sum((values[j]*B[j]for j in range(len(B))),np.zeros_like(A));assert np.array_equal(rec,A)
            return f,fm,rec
        return f,fm,None
    c=n//2
    masks={'center3':[i*n+j for i in range(c-1,c+2)for j in range(c-1,c+2)],'center cross':[i*n+j for i in range(n)for j in range(n)if i==c or j==c],'outer ring':[i*n+j for i in range(n)for j in range(n)if i in (0,n-1)or j in (0,n-1)]}
    if n==7:masks['center5']=[i*n+j for i in range(1,6)for j in range(1,6)]
    for label,E in masks.items():
        f,fm,rec=recover(E);print(name,label,'erased',len(E),'free Q/GF29',f,fm,'exact recovered',len(E)if rec is not None else 0)
        if label=='center3':print('reconstructed core',rec[c-1:c+2,c-1:c+2].tolist())
        if label=='center5':
            e=set(E);u=[i for i in range(len(B))if i in e and n*n-1-i in e];p=H[:,u].rref()[1]
            free=[u[i]for i in range(len(u))if i not in p];E=[i for i in E if i not in free]
            ff,ffm,rr=recover(E);assert len(free)==6 and rr is not None;print('center5 six supplied, remaining erased',len(E),'exact',len(E))
    count=0
    for i in range(n):
        for j in range(n):
            for d in [-1,1]:
                y=A.copy();y[i,j]+=d;r=y.sum(1)-S;c=y.sum(0)-S;rr=np.flatnonzero(r);cc=np.flatnonzero(c)
                assert len(rr)==len(cc)==1 and r[rr[0]]==c[cc[0]]
                y[rr[0],cc[0]]-=r[rr[0]];assert np.array_equal(y,A);count+=1
    print(name,'single +/-1 errors exact',count)
# Posthoc explicit formula equivalent to tested core linear system.
for name,a in zip(['instruction','audio','wisdom'],SQUARES):
    n=len(a);z=n//2;S=a[0].sum();u=a.copy();u[z-1:z+2,z-1:z+2]=0
    r=S-u[z-1].sum();R=S-u[z].sum();C=S-u[:,z].sum();d1=S-u.trace();d2=S-np.fliplr(u).trace()
    num=d1+d2+C-2*r;assert num%3==0;e=num//3
    assert all((i-e)%2==0 for i in (C,R,d1,d2))
    b=(C-e)//2;v=(R-e)//2;x=(d1-e)//2;y=(d2-e)//2
    B=np.array([[x,b,y],[v,e,v],[y,b,x]])
    assert np.array_equal(B,a[z-1:z+2,z-1:z+2])
    print(name,'explicit core residuals r,R,C,D1,D2',r,R,C,d1,d2,'center numerator',num,'center',e)
