"""R43f cubic position recovery with integer arithmetic.
Run: python r43f_cubic.py data.json sections.json canon.hex
"""
import contextlib,io,math,itertools
from collections import Counter
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import r43d_source as source
def sig(x):
    w=np.arange(1,len(x)+1,dtype=np.int64)
    return np.array([x@w,x@(w**2),x@(w**3)])
def recover(a,delta):
    w,v,u=map(int,delta)
    if w==0 or v%w or u%w:return None
    s=v//w;r=u//w;p=s*s-r
    disc=s*s-4*p
    if disc<0:return None
    z=math.isqrt(disc)
    if z*z!=disc or (s-z)%2:return None
    i=(s-z)//2;j=(s+z)//2
    if not 1<=i<j<=len(a):return None
    i-=1;j-=1
    b=a.copy();b[i],b[j]=b[j],b[i]
    if not np.array_equal(sig(b)-sig(a),delta):return None
    return b,(i,j)
def audit(G):
    out=Counter()
    for x in G:
        p=[(i,j)for i in range(len(x))for j in range(i+1,len(x))if x[i]!=x[j]];S=sig(x)
        for i,j in p:
            y=x.copy();y[i],y[j]=y[j],y[i]
            got=recover(y,S-sig(y));assert got is not None and np.array_equal(got[0],x) and got[1]==(i,j)
            out['single']+=1;out['exact']+=1
        for (i,j),(k,l)in itertools.combinations(p,2):
            if len({i,j,k,l})!=4:continue
            y=x.copy();y[i],y[j]=y[j],y[i];y[k],y[l]=y[l],y[k]
            out['double']+=1;got=recover(y,S-sig(y))
            if got is None:out['double rejected']+=1
            else:
                assert not np.array_equal(got[0],x);out['double wrong']+=1
    return dict(out)
G=source.G;print('opening',audit(G))
known=[q for k in source.D if k!='007_sign_post_cross'for q in source.decode(k)if len(q)==7]
print('known seven',audit(known))
