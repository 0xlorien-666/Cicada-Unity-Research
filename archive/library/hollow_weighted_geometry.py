import numpy as np,zipfile,json
from scipy.special import ellipe,ellipeinc,ellipk,ellipkinc
from scipy.optimize import brentq
from sympy import primerange
from pathlib import Path
z=zipfile.ZipFile(Path(__file__).parent/'recovered/cicada_tools-main.zip'); A='ᚠᚢᚦᚩᚱᚳᚷᚹᚻᚾᛁᛄᛇᛈᛉᛋᛏᛒᛒᛖᛗᛚᛝᛟᛞᚪᚫᚣᛡᛠ'.replace('ᛒᛒ','ᛒ'); gp=np.array(list(primerange(2,110))); assert len(A)==29
j=json.loads(z.read(next(n for n in z.namelist() if n.endswith('/015_hollow/section.json')))); h=np.array([A.index(c) for p in j['pages'] for c in p['text'] if c in A]);assert len(h)==308
# Fit the original five measured dots, no manuscript-dependent tuning.
p=np.array([[1296.931,2866.789],[1527.153,2936.153],[796.941,3105.773],[1479.265,3127.5],[992.5,3166.637]])
u=(p-p.mean(0))/400;x,y=u.T;_,_,vt=np.linalg.svd(np.c_[x*x,x*y,y*y,x,y,np.ones(5)]);aa,bb,cc,dd,ee,ff=vt[-1];Q=np.array([[aa,bb/2],[bb/2,cc]]);l=np.array([dd,ee]);c=-np.linalg.solve(Q,l)/2;k=-(c@Q@c+l@c+ff);M=Q/k/400**2;v,V=np.linalg.eigh(M);a,b=1/np.sqrt(v);v0=V[:,0]*np.sign(V[0,0]);R=np.stack([v0,[-v0[1],v0[0]]],axis=1);center=p.mean(0)+400*c;m=1-(b/a)**2;E=ellipe(m);K=ellipk(m)
def arc(t):return (ellipeinc(t-np.pi/2,m)+E)/(4*E)
def period(t):return (ellipkinc(t-np.pi/2,m)+K)/(4*K)
q=(p-center)@R;th=np.sort(np.arctan2(q[:,1]/b,q[:,0]/a)%(2*np.pi));print('a,b,m,C,area',a,b,m,4*a*E,np.pi*a*b)
for name,f in [('area',lambda t:t/(2*np.pi)),('arc',arc),('period',period)]:
 ph=f(th);print('dot gaps',name,np.round(np.diff(np.r_[ph,ph[0]+1]),6))
t=brentq(lambda t:arc(t)-.125,0,np.pi/2);print('equal-area eighth angle',45,'equal-arc eighth angle',np.degrees(t),'arc at area eighth',arc(np.pi/4))
# fixed geometry: each row uses 16 equal central-polar angles or area angles; edge weights in base 60 (mean 60). For the two halves use identical weights, no fitting. Also 5 measured gaps repeated across rows, in sorted angle order.
angles=np.linspace(0,2*np.pi,17);theta=np.unwrap(np.arctan2(a*np.sin(angles),b*np.cos(angles)));theta[-1]=2*np.pi
weights={}
for name,phase in [('equal-polar area',theta/(2*np.pi)),('equal-polar arc',arc(theta)),('equal-polar period',period(theta)),('equal-area arc',arc(angles)),('equal-area period',period(angles))]:
 weights[name]=np.rint(np.diff(phase)*16*60).astype(int)%29
for name,f in [('five-dot area',lambda t:t/(2*np.pi)),('five-dot arc',arc),('five-dot period',period)]:
 ph=f(th); w=np.rint(np.diff(np.r_[ph,ph[0]+1])*5*60).astype(int)%29;weights[name]=np.resize(w,16)
# edge average: weight*(u_i+u_(i+1))/2; compare two halves using different coordinate representations. Same weights cannot produce new matches unless weight zero, so exclude degenerate edges. Test phase switches between all predefined pairs, including uniform.
weights['uniform']=np.ones(16,int)* (60%29)
W=np.array(list(weights.values()));print('weights mod29',weights)
ids=np.arange(308).reshape(14,22)[3:11,3:19];r,c=np.indices((14,22));depth=np.minimum.reduce([r,13-r,c,21-c]).ravel()
def metrics(arr):
 g=arr[:,ids];u=g[:,:4];v=g[:,4:];good=v==14*u%29;old=good & np.roll(good,-1,axis=2);U=(u+np.roll(u,-1,axis=2))*15%29;V=(v+np.roll(v,-1,axis=2))*15%29
 # count only edges whose two raw relations do not already explain it, avoid zero weights
 res=[]
 for i,w in enumerate(W):
  for j,z in enumerate(W):
   if i==j:continue
   eligible=(w!=0)&(z!=0)
   res.append((((V*z-14*U*w)%29==0)&~old&eligible).sum((1,2)))
 return np.array(res).T
pairs=[(i,j) for i in weights for j in weights if i!=j];obs=metrics(h[None])[0];ix=np.argmax(obs);print('max novel weighted edge matches',obs[ix],pairs[ix],'top',[(pairs[i],int(obs[i])) for i in np.argsort(obs)[-5:][::-1]])
# condition on the original 13 raw anchors; preserve all lower-page inventories, reject extra raw matches.
rng=np.random.default_rng(1729);u=h[ids[:4]];v=h[ids[4:]];good=(v==14*u%29).ravel();lower=ids[4:].ravel();B=20000;counts=[];n=0
for _ in range(20):
 arr=np.tile(h,(1000,1))
 for pg in [lower[lower<232],lower[lower>=232]]:
  k=np.intersect1d(pg,lower[~good]);arr[:,k]=rng.permuted(arr[:,k],axis=1)
 keep=(arr[:,ids[4:]]==14*u%29).sum((1,2))==good.sum();arr=arr[keep];n+=len(arr);counts.extend(metrics(arr).max(1))
print('conditional controls',n,'exceed',np.sum(np.array(counts)>=obs[ix]),'mean max',np.mean(counts),'original matches',good.sum())
# even closed loops have one-dimensional null space; inspect alternating sums and known F anchors, verify exact reconstruction from weighted means and first rune.
for k in range(7):
 y=x=k;yy=13-k;xx=21-k;ii=[y*22+i for i in range(x,xx+1)]+[i*22+xx for i in range(y+1,yy+1)]+[yy*22+i for i in range(xx-1,x-1,-1)]+[i*22+x for i in range(yy-1,y,-1)]
 v=h[ii];w=(np.arange(len(v))%28)+1;area=w*(v+np.roll(v,-1))*15%29;rec=[int(v[0])]
 for i in range(len(v)-1):rec.append((2*int(area[i])*pow(int(w[i]),-1,29)-rec[-1])%29)
 assert np.array_equal(rec,v)
 s=(-1)**np.arange(len(v));print('ring',k+1,'length',len(v),'F anchors',np.flatnonzero(v==0).tolist(),'alternating index sum',int(v@s),'alternating GP sum',int(gp[v]@s),'reconstructed',len(rec))
