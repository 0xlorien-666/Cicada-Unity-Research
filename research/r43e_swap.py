"""R43e exact single-swap geometry; imports R43d source/decoded groups.
Run: python r43e_swap.py data.json sections.json canon.hex
The only use of supplied checksums is calibration.
"""
import contextlib,io,sys,itertools
from collections import Counter
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import r43d_source as source
P=source.P
def signature(a):
    w=np.arange(1,len(a)+1);return np.array([a@w,P[a]@w,a@(w*w)])
def syndrome(a,i,j):
    dw=(i-j)*(int(a[j])-int(a[i]))
    dg=(i-j)*(int(P[a[j]])-int(P[a[i]]))
    dv=(i+j+2)*dw
    return (dw,dg,dv)
def candidates(a,s):
    dw,dg,dv=map(int,s)
    if dw==0 or dv%dw:return [],[]
    pos=dv//dw
    vw=[];vgw=[]
    for i in range(len(a)):
        j=pos-i-2
        if not i<j<len(a):continue
        v=syndrome(a,i,j)
        if v[0]!=dw:continue
        vw.append((i,j))
        if v[1]==dg:vgw.append((i,j))
    return vw,vgw
def audit(G):
    out=Counter()
    for x in G:
        pairs=[(i,j)for i in range(len(x))for j in range(i+1,len(x))if x[i]!=x[j]]
        S=signature(x)
        for i,j in pairs:
            y=x.copy();y[i],y[j]=y[j],y[i]
            obs=signature(y)-S;assert tuple(obs)==syndrome(x,i,j) and obs[2]//obs[0]==i+j+2
            b,c=candidates(y,-obs)
            assert (i,j)in b and (i,j)in c
            out['single']+=1;out['unique WV']+=len(b)==1;out['unique WGV']+=len(c)==1
            out['max WV']=max(out['max WV'],len(b));out['max WGV']=max(out['max WGV'],len(c))
        for (i,j),(k,l) in itertools.combinations(pairs,2):
            if len({i,j,k,l})<4:continue
            y=x.copy();y[i],y[j]=y[j],y[i];y[k],y[l]=y[l],y[k]
            obs=S-signature(y);b,c=candidates(y,obs);out['double']+=1
            if len(c)==0:out['double rejected']+=1
            elif len(c)>1:out['double ambiguous']+=1
            else:
                a,z=c[0];y[a],y[z]=y[z],y[a];assert not np.array_equal(y,x)
                out['double unique wrong']+=1
    return dict(out)
G=source.G;print('opening all groups',len(G),audit(G))
print('opening seven groups',sum(len(q)==7 for q in G),audit([q for q in G if len(q)==7]))
known=[q for k in source.D if k!='007_sign_post_cross' for q in source.decode(k)if len(q)==7]
print('known decoded seven groups',len(known),audit(known))
x=np.concatenate(G)[376:383];print('historical target',audit([x]))
