from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from itertools import product
from scipy.stats import chisquare
rng=np.random.default_rng(421159)
z2=zipfile.ZipFile(Path(__file__).with_name('iddqd-master.zip'))
w=np.frombuffer(z2.read(next(n for n in z2.namelist() if n.endswith('/wisdom'))),np.uint8).astype(np.int64)
f=np.frombuffer(z2.read(next(n for n in z2.namelist() if n.endswith('/folly'))),np.uint8)
print('source sizes',len(w),len(f),'equal',np.array_equal(w,f))
# Centered 29 square: exact double cover of residues, rotation equivariant.
y,x=np.mgrid[-14:15,-14:15];res=(x+29*y)%421
print('square residue multiplicities',collections.Counter(np.bincount(res.ravel())))
print('rotation equivariance',np.array_equal((-y+29*x)%421,29*res%421))
idx=np.argsort(res.ravel(),kind='stable')[1:].reshape(420,2)
print('pair displacement counts',collections.Counter(tuple(t) for t in np.stack([x.ravel()[idx[:,1]]-x.ravel()[idx[:,0]],y.ravel()[idx[:,1]]-y.ravel()[idx[:,0]]],axis=1)))
# 4 possible layouts (contiguous / interleaved blocks, extra byte first/last). Pair binary values by field residue, compare across 4 matrices.
layouts=[]; lab=[]
for mode in range(2):
 a0=w.reshape(4,842) if mode==0 else w.reshape(842,4).T
 for drop in [0,1]:
  q=a0[:,1:] if drop==0 else a0[:,:-1]
  extra=a0[:,0] if drop==0 else a0[:,-1]
  print('layout',mode,drop,'extra bytes',extra.tolist(),'center bytes',q[:,420].tolist())
  layouts.append(q);lab.append((mode,drop))
L=np.array(layouts)
def metrics(L):
 A=L[:,:,idx[:,0]];B=L[:,:,idx[:,1]]
 r=[]
 for aa,bb in zip(A,B):
  r.append([np.mean(aa==bb),np.corrcoef(aa.ravel(),bb.ravel())[0,1],np.mean(np.unpackbits((aa^bb).astype(np.uint8),axis=-1))])
 return np.array(r)
ob=metrics(L); print('pair metrics equality,corr,bit difference',ob.tolist())
# compare max departures across layouts under permutation of positions (same permutation per block/layout)
scale=np.array([np.sqrt((1/256)*(255/256)/1680),1/np.sqrt(1680),.5/np.sqrt(1680*8)])
center=np.array([1/256,0,.5]); s=np.max(abs((ob-center)/scale)); hits=0
for _ in range(999):
 q=metrics(L[:,:,rng.permutation(841)]);hits+=np.max(abs((q-center)/scale))>=s
print('pair omnibus',s,hits,999)
# Collapse the double-cover to one number per field residue per matrix, thus 4*420=1680. Exact heldout scoring.
c=np.ones((29,29));
for i in solved:
 r=decode(i);np.add.at(c,(r[:-1],r[1:]),1)
Q=np.log(c/c.sum(1,keepdims=True))-np.log(c.sum(0)/c.sum())
score=lambda r:Q[r[...,:-1],r[...,1:]].mean(-1)
y=raw(13);cut=sum(len(r) for _,_,r in list(page_arrays(13))[:3]);print('cuneiform cut',cut,len(y))
K=[];names=[]
for li,q in enumerate(L):
 A=q[:,idx[:,0]];B=q[:,idx[:,1]]
 for op,U in [('xor',A^B),('sum',A+B),('diff',A-B),('left',A),('right',B)]:
  for mult in [1,20,29,159]:
   V=np.array([U[j,(np.arange(1,421)*pow(mult,j,421)%421)-1] for j in range(4)])
   for read,Z in [('block',V.ravel()),('interleave',V.T.ravel())]:
    for sign in [-1,1]:K.append(sign*Z%29);names.append((lab[li],op,mult,read,sign))
K=np.array(K);i=score((y[:cut]+K[:,:cut])%29).argmax();obs=score((y[cut:]+K[i,cut:])%29);hits=0
for _ in range(199):
 k=np.roll(K,int(rng.integers(1,1680)),axis=1);j=score((y[:cut]+k[:,:cut])%29).argmax();hits+=score((y[cut:]+k[j,cut:])%29)>=obs
print('double cover keys',len(K),'winner',names[i],'heldout',obs,'raw',score(y[cut:]),'controls',hits,199)
# 2013 mask as an exact 29x16 pattern: compare cyclic rows/columns under GF2 and transpose.
mask=np.zeros(464,dtype=int);mask[20:200]=1;M=mask.reshape(16,29);print('mask row sums',M.sum(1).tolist(),'column sums',M.sum(0).tolist())
print('mask rank real',np.linalg.matrix_rank(M),'row transition positions',np.flatnonzero(np.diff(mask))+1)
# Full six-page finite-field Fourier transform, choosing smallest prime 1 mod 1638. No complex rounding.
pages={p['number']:r for i in range(7,18) for p,t,r in page_arrays(i)}; ids=[11,17,21,25,41,44];R=np.array([pages[i] for i in ids]);n=R.size
p=next(k*n+1 for k in range(1,1000) if sp.isprime(k*n+1));root=pow(int(sp.primitive_root(p)),(p-1)//n,p)
print('NTT',n,p,root,'order',sp.n_order(root,p))
# factored roots table, multiply exact int64; compare zeros excluding DC in two readings and two representations.
pows=np.array([pow(root,i,p) for i in range(n)],np.int64);D=pows[(np.arange(n)[:,None]*np.arange(n)[None,:])%n]
def make(R): return np.array([R.ravel(),R.T.ravel(),gp[R].ravel(),gp[R].T.ravel()])
obs0=make(R)@D%p;zeros=[(np.flatnonzero(o[1:]==0)+1).tolist() for o in obs0]; print('NTT zero bins',zeros)
# preserve each page's F positions, full model search for zero bins per model
hits=np.zeros(4,int);mx=0;cnt=np.array([len(q) for q in zeros]);means=np.zeros(4,float)
for _ in range(99):
 S=R.copy()
 for r in S:
  ii=r!=0;r[ii]=rng.permutation(r[ii])
 zc=np.sum((make(S)@D%p)[:,1:]==0,axis=1);hits+=zc>=cnt;mx+=zc.max()>=cnt.max();means+=zc
print('NTT controls',hits.tolist(),99,'means',(means/99).tolist(),'max',mx)
# Page mapping holdout: independent exact 180 distance and mirror geometry (the pair overlap selected previously); compare number of equal masked states in 6x273.
# Historical rectangle difference of prime indices (not values) is fixed 180. Compare row/col of 47 and 227 in 7x39.
for q in [47,134,227]:
 i=q-1; print('cancellation coords',q,'7x39',(i//39+1,i%39+1),'7x3x13',(i//39+1,i%39//13+1,i%13+1),'checksum',gp[R[:,i]].sum(),'runes',''.join(a[j] for j in R[:,i]))
print('middle reflection coordinate',137,'center value',gp[R[:,136]].sum())
# check runes of all 3 positions against retained/missing split (not independently selected)
for q in [47,134,227]:
 v=gp[R[:,q-1]];print('missing components',q,v[v>=73].tolist(),v[v>=73].sum(),v[v<73].sum())
