import numpy as np
from collections import Counter
from itertools import product
p=29
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
C=np.array([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]])
# F29(sqrt(2)), 2 is nonsquare.
assert pow(2,14,29)==28
def mul(u,v):
 a,b=u;c,d=v;return ((a*c+2*b*d)%p,(a*d+b*c)%p)
def pw(u,k):
 r=(1,0)
 for _ in range(k):r=mul(r,u)
 return r
roots=[u for u in product(range(p),repeat=2) if u!=(1,0) and pw(u,5)==(1,0)]
print('order 5 roots',roots)
root=roots[0]; r7=[i for i in range(2,p) if pow(i,7,p)==1];print('order 7 roots',r7)
def ft(M,r):
 n=len(M);h=n//2;coords=np.arange(n)-h
 weights=np.array([[pw(r,int((i*j)%n)) for j in coords] for i in coords])
 R,I=weights[:,:,0],weights[:,:,1]
 real=(R@M@R.T+2*I@M@I.T)%p;imag=(I@M@R.T+R@M@I.T)%p
 assert not np.any(imag)
 return real
for M in [A,B,C]:
 n=len(M);assert np.all(M.sum(0)==M.sum(1)[0]) and np.all(M.sum(1)==M.sum(1)[0]);assert np.trace(M)==np.trace(M[:,::-1])==M.sum(1)[0];assert np.array_equal(M,M[::-1,::-1])
 F=ft(M,root if n==5 else (7,0));print('centered finite spectrum',n, F.tolist());print('axis nonDC zero',np.count_nonzero(F[n//2])-1,np.count_nonzero(F[:,n//2])-1)
# 8 independent low frequency pairs, positive row frequencies and nonzero column frequencies.
def v(F):
 h=len(F)//2;return F[np.ix_([h+1,h+2],[h-2,h-1,h+1,h+2])].ravel()
def d4(M):
 out=[]
 for k in range(4):
  for X in [np.rot90(M,k),np.fliplr(np.rot90(M,k))]:
   if not any(np.array_equal(X,Y) for Y in out):out.append(X)
 return out
# fixed orientation, fixed smallest fifth root and root 7. Solve for arbitrary coefficients, not offset (DC excluded).
a,b,c=v(ft(A,root)),v(ft(B,root)),v(ft(C,(7,0)))
coef=np.array(list(product(range(p),repeat=2)))
P=(coef[:,0,None]*a+coef[:,1,None]*b)%p
scores=(P==c).sum(1);print('fixed low modes',a.tolist(),b.tolist(),c.tolist());print('fixed best matches',scores.max(),'exact',sum(scores==8))
train=(P[:,:4]==c[:4]).sum(1);i=np.flatnonzero(train==train.max());print('fixed first4 train',train.max(),'ties',len(i),'held distribution',Counter((P[i,4:]==c[4:]).sum(1)))
# Every root choice and relative orientation; choose coefficients from first4 only. Both 5 squares independently oriented, same root choice. 7 fixed orientation (relative orientation covered).
V=[]
for r in roots:
 for x,y in product(d4(A),d4(B)):
  aa,bb=v(ft(x,r)),v(ft(y,r));V.append((coef[:,0,None]*aa+coef[:,1,None]*bb)%p)
Pall=np.unique(np.concatenate(V),axis=0);print('distinct predictions over root/orientation/coeff choices',len(Pall))
Cs=np.stack([v(ft(C,(r,0))) for r in r7]);print('expanded best',max(np.max((Pall==cc).sum(1)) for cc in Cs),'of8')
# Portrait edge fixes a=7,c=15; b ranges 10..31. Reconstruct missing block and its reflection.
def completion(b):
 X=C.copy();a=7;c=15;tile=np.array([[2*a+2*b+3*c-78,100-a-2*b-2*c,203-a-c],[360-2*a-b-2*c,38+a+b+2*c,a],[110-b-c,b,c]])
 X[:3,4:]=tile;X[4:,:3]=tile[::-1,::-1];assert np.all(X.sum(0)==1033) and np.all(X.sum(1)==1033) and np.trace(X)==np.trace(X[:,::-1])==1033
 return X
results=[]
for q in range(10,32):
 X=completion(q);cs=[v(ft(X,(r,0))) for r in r7]
 fixed=int(((P==v(ft(X,(7,0)))).sum(1)).max());expanded=max(int((Pall==cc).sum(1).max()) for cc in cs)
 # centered complex Fourier energy criteria, no fitting, prefer sparse high frequencies or low modes near span.
 z=np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(X))).real
 low=z[1:6,1:6].copy();high=float((z*z).sum()-(low*low).sum());
 results.append((q,fixed,expanded,high))
print('b candidate results (b,fixed matches,expanded matches,high frequency energy)');print(*results,sep='\n')
print('best fixed b',[q for q,f,e,h in results if f==max(x[1] for x in results)])
print('best expanded b',[q for q,f,e,h in results if e==max(x[2] for x in results)])
print('min high energy b',min(results,key=lambda x:x[3])[0]); print('actual b=23 high-energy rank',1+sum(x[3]<next(y[3] for y in results if y[0]==23) for x in results))
# A true positive control low modes exactly synthesized from A/B, tests if search detects correct coefficients.
synt=(3*a+7*b)%p; print('synthetic exact matches',max((P==synt).sum(1)), 'coefficients',coef[np.all(P==synt,axis=1)].tolist())
# Same-size spectral complement: any common linear combination cancels at most some independent nonzero modes.
print('A/B fixed nonzero offaxis vectors',np.count_nonzero(a),np.count_nonzero(b)); print('ratio B/A',[(int(y)*pow(int(x),-1,p))%p if x else None for x,y in zip(a,b)])
# Uniform controls in same dimension: 7x7 magic constraints in frequency representation leave 16 free variables.
# For fixed low eight modes, diagonal constraints can be fulfilled by the remaining ten independent modes.
rng=np.random.default_rng(20261214);n=20000
random=rng.integers(0,p,(n,8)); mx=[]
for i in range(0,n,100):mx.extend(np.max((random[i:i+100,None,:]==P[None,:,:]).sum(2),axis=1))
print('fixed random low-mode maxima',dict(sorted(Counter(mx).items())), 'tail',sum(x>=scores.max() for x in mx),'/',n)
# Same size: magic diagonal constraints force two pairs to be negatives, hence ratios repeat automatically.
assert (a[1]+a[4])%p==(a[2]+a[7])%p==(b[1]+b[4])%p==(b[2]+b[7])%p==0
rat=b*np.array([pow(int(x),-1,p) for x in a])%p
unique=[0,1,2,3,5,6];r=rat[unique];print('independent A/B ratios',r.tolist(),'max multiplicity',max(Counter(r).values()))
R=rng.integers(0,p,(100000,6));counts=np.stack([(R==j).sum(1) for j in range(p)],axis=1);print('same-size independent ratio collision null',int((counts.max(1)>=max(Counter(r).values())).sum()),'/100000')
