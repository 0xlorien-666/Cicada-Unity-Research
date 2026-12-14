from pathlib import Path
import sys,json
from collections import Counter
import numpy as np
from sympy import n_order
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
# Optional source file: public repository /008_spirals/section.json; or temporary transcription with === page separators.
p=Path(sys.argv[1]); txt=p.read_text(); s=[v['text'] for v in json.loads(txt)['pages'] if 3<=v['number']<=6] if p.suffix=='.json' else txt.split('===')
sp=[ix(t) for t in s];assert [len(t) for t in sp]==[217,261,263,196]
M=np.r_[x[262:],*sp]; assert len(M)==1404
U=M[:702].reshape(27,26); V=M[702:].reshape(26,27)
print('702 source candidate pages 1-6:',len(M),'GP halves',P[U].sum(),P[V].sum(),'indices',U.sum(),V.sum(),'F counts',np.sum(U==0),np.sum(V==0))
print('overlap with EE source addresses 263-729:',len(x[262:]))
# Test transpose hypothesis for mixed channels, all independent flips, sign/affine mappings. Heldout alternating.
C=V.T; f=[C,C[::-1],C[:,::-1],C[::-1,::-1]]
Y=U.ravel(); models=np.stack([(a*w.ravel()+b)%29 for w in f for a in range(1,29) for b in range(29)])
score=(models[:,::2]==Y[::2]).sum(1); j=np.argmax(score)
print('mixed transpose raw matches by flip',[int((U==w).sum()) for w in f], 'sign-reversed',[int((U==(-w)%29).sum()) for w in f]); print('affine model count',len(models),'best train',score[j],'/351','heldout',sum(models[j,1::2]==Y[1::2]),'/351','max all',max((models==Y).sum(1)))
rng=np.random.default_rng(5329); obs=np.array([sum(models[j,1::2]==Y[1::2]),max((models==Y).sum(1))]); null=[]
# independent permutation of second half, preserve first half and rune inventories (overlap remains between EE and first mixed, not between mixed halves)
for k in range(1000):
 y=rng.permutation(Y); a=(models[:,::2]==y[::2]).sum(1); h=np.argmax(a);null.append([sum(models[h,1::2]==y[1::2]),max((models==y).sum(1))])
null=np.array(null);print('mixed null mean',null.mean(0),'p upper',(1+(null>=obs).sum(0))/1001)
# Modulo-29 exact rank, 53 axis. Symmetric and antisymmetric extension and projection matrices.
def rank(a):
 a=np.array(a,dtype=np.int64)%29;r=0
 for j in range(a.shape[1]):
  k=np.flatnonzero(a[r:,j]);
  if not len(k):continue
  k=k[0]+r;a[[k,r]]=a[[r,k]];a[r]=a[r]*pow(int(a[r,j]),-1,29)%29
  f=a[:,j].copy();f[r]=0;a=(a-f[:,None]*a[r])%29
  r+=1
  if r==len(a):break
 return r
n=53;i=np.arange(n);J=(-i)%n;E=np.zeros((53,27),int);O=np.zeros((53,26),int);E[i,np.minimum(i,J)]=1
for j in range(1,27): O[j,j-1]=1;O[-j,j-1]=-1
Pe=(np.eye(53,dtype=int)[:27]+np.eye(53,dtype=int)[J[:27]])*15%29
Po=(np.eye(53,dtype=int)[1:27]-np.eye(53,dtype=int)[J[1:27]])*15%29
print('parity identity',np.array_equal(Pe@E%29,np.eye(27,dtype=int)),np.array_equal(Po@O%29,np.eye(26,dtype=int)))
print('multipliers preserve parity',all(np.all(Pe@O[(i*p)%53]%29==0) and np.all(Po@E[(i*p)%53]%29==0) for p in range(1,53)))
B=[Pe@O[(i+s)%53]%29 for s in range(53)]; print('shifted odd -> even rank distribution',dict(Counter(rank(b) for b in B)))
# A square centered at a half-turn symmetry has only EE and OO, and all ordinary row/col sums equal iff the EE component's weighted margins equal.
W=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
I=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
Q=np.array([[7,375,236,190,27,17,181],[351,223,14,47,293,98,7],[456,232,121,114,72,23,15],[16,65,270,331,270,65,16],[15,23,72,114,121,232,456],[7,98,293,47,14,223,351],[181,17,27,190,236,375,7]])
for name,T in [('Wisdom',W),('Instruction',I),('Audio',Q)]:
 print(name,'half-turn',np.array_equal(T,T[::-1,::-1]),'nonzero four parity channels numerator',[int(np.count_nonzero(T+a*T[::-1]+b*T[:,::-1]+a*b*T[::-1,::-1])) for a,b in [(1,1),(1,-1),(-1,1),(-1,-1)]])
# Real LP2 EE candidate and original magic-square weighted margins, test every possible centre index along each axis. Other axis permutations do not change weighted sum histograms.
for name,X in [('indices',x.reshape(27,27)),('GP',P[x].reshape(27,27)%29),('GP-index differential',(P[x]-4*x).reshape(27,27)%29)]:
 rows=np.stack([(2*X.sum(1)-X[:,c])%29 for c in range(27)])
 cols=np.stack([(2*X.sum(0)-X[r,:])%29 for r in range(27)])
 # any global affine bijection preserves equalities; common same constant for rows & columns
 rcount=np.array([np.bincount(y,minlength=29) for y in rows]);ccount=np.array([np.bincount(y,minlength=29) for y in cols]);print('magic margins',name,'baseline distinct',len(set(rows[0])),len(set(cols[0])),'best same constant count (out of 54)',(rcount[:,None,:]+ccount[None,:,:]).max(),'best each',rcount.max(),ccount.max())
# Demonstration of translating even-even projection to obtain missing odd-even and even-odd channels.
# Solve via inverse of a full column rank rectangular matrix by retaining independent rows.
def solve(A,Y):
 A=A.copy()%29; Y=Y.copy()%29
 n=A.shape[1];r=0
 for c in range(n):
  k=np.flatnonzero(A[r:,c]); assert len(k);k=k[0]+r;A[[r,k]]=A[[k,r]];Y[[r,k]]=Y[[k,r]]
  a=pow(int(A[r,c]),-1,29);A[r]=A[r]*a%29;Y[r]=Y[r]*a%29
  v=A[:,c].copy();v[r]=0;A=(A-v[:,None]*A[r])%29;Y=(Y-v[:,None]*Y[r])%29;r+=1
 assert np.all(Y[r:]==0);return Y[:n]
F=rng.integers(0,29,(53,53));ee=Pe@F@Pe.T%29;oo=Po@F@Po.T%29;oe=Po@F@Pe.T%29;eo=Pe@F@Po.T%29
for s in [1,1033%53,3301%53,99%53,110%53]:
 A=Pe@E[(i+s)%53]%29;Bs=Pe@O[(i+s)%53]%29
 y=Pe@F[(i+s)%53,:]@Pe.T%29;z=Pe@F[:,(i+s)%53]@Pe.T%29
 r=solve(Bs,(y-A@ee)%29);c=solve(Bs,(z-ee@A.T).T%29).T
 reconstructed=(E@ee@E.T+O@oo@O.T+O@r@E.T+E@c@O.T)%29
 assert np.array_equal(F,reconstructed); print('shift',s,'two mixed channels exact',np.array_equal(r,oe),np.array_equal(c,eo),'full recovery',np.count_nonzero(F==reconstructed))
print('ord_53(29)',n_order(29,53),'29^13 mod53',pow(29,13,53),'29^26',pow(29,26,53))

# Compare nearby odd dimensions: rank depends on gcd, not on the numerical name of the multiplier.
from math import gcd
for n2 in (51,53,55):
 i2=np.arange(n2);h=n2//2;J2=(-i2)%n2;O2=np.zeros((n2,h),int)
 for j2 in range(1,h+1):O2[j2,j2-1]=1;O2[-j2,j2-1]=-1
 Pe2=(np.eye(n2,dtype=int)[:h+1]+np.eye(n2,dtype=int)[J2[:h+1]])*15%29
 ranks=[rank(Pe2@O2[(i2+s)%n2]%29) for s in range(n2)]
 assert all(r==(n2-gcd(n2,s))//2 for s,r in enumerate(ranks))
 print('nearby dimension',n2,'shift rank distribution',dict(sorted(Counter(ranks).items())))
# A translated odd channel still has zero weighted sum; omit centre observation, leaving 26 per column.
print('omit centre rank for all shifts',dict(Counter(rank(b[1:]) for b in B)))
for s in [1,26,15,46,4]:
 a=Pe@E[(i+s)%53]%29;b=B[s];y=(Pe@F[(i+s)%53,:]@Pe.T-a@ee)%29;z=(Pe@F[:,(i+s)%53]@Pe.T-ee@a.T)%29
 assert np.all((y[0]+2*y[1:].sum(0))%29==0) and np.all((z[:,0]+2*z[:,1:].sum(1))%29==0)
 r=solve(b[1:],y[1:]);c=solve(b[1:],z[:,1:].T).T
 assert np.array_equal(r,oe) and np.array_equal(c,eo)
print('two shifted views reduced to exactly',26*27,'observations each, recovery 2809/2809 for five shifts')
# One diagonal shift: two image subspaces (26x27) and (27x26) intersect in a 26x26 subspace.
print('one simultaneous shift: additional rank',2*26*27-26**2,'remaining kernel dimension',26**2)
