from pathlib import Path
from collections import Counter
import numpy as np
R=Path(__file__).parent
exec((R/'cicada_two_leads_audit.py').read_text().split('for name,v in')[0])
# Public page-count table, Dukotah STATS.md, mapped to actual LP2 book page numbers per PAGE-NUMBERING.md.
counts=[262,266,201,217,261,263,196,208,255,268,263,273,261,272,137,159,267,273,260,271,269,273,131,213,270,273,265,234,269,277,263,269,121,214,261,271,238,228,228,240,231,273,272,274,273,270,270,274,271,66,0,92,263,179,232,76,85,95]
assert len(counts)==58 and sum(counts[:56])==12956
sections=[(0,2),(3,7),(8,14),(15,22),(23,26),(27,32),(33,39),(40,53),(54,55),(56,57)]
print('sections',[(i,j,sum(counts[i:j+1])) for i,j in sections])
for target in (676,702,729,1404,2809):
 matches=[(i,j) for i in range(58) for j in range(i,58) if counts[i] and counts[j] and sum(counts[i:j+1])==target]; near=sorted((abs(sum(counts[i:j+1])-target),i,j,sum(counts[i:j+1])) for i in range(58) for j in range(i,58) if counts[i] and counts[j])[:5];print('target',target,'whole-page matches',matches,'nearest',near)
# Reflection-fold pair: zero and 26 collapse together after sign-class permutation.
a=np.arange(729);idx=np.arange(729)
def perm(p):
 t=np.arange(27)*p%53;return np.minimum(t,53-t)
def mapping(p,q):return (perm(p)[a//27]%26)*26+perm(q)[a%27]%26
def mat(m):
 out=np.zeros((676,729),dtype=np.int16);out[m,idx]=1;return out
def fold(m,v):return np.bincount(m,weights=v,minlength=676).astype(int)%29
def rref(M):
 M=M.copy().astype(np.int32)%29; piv=[];r=0
 for j in range(M.shape[1]):
  nz=np.flatnonzero(M[r:,j]);
  if not len(nz):continue
  k=r+nz[0]; M[[r,k]]=M[[k,r]]; M[r]=(M[r]*pow(int(M[r,j]),-1,29))%29
  f=M[:,j].copy();f[r]=0; ids=np.flatnonzero(f);M[ids]=(M[ids]-f[ids,None]*M[r])%29;piv.append(j);r+=1
  if r==len(M):break
 return M,piv
m0=mapping(1,1)
for p in (1033,3301):
 mp=mapping(p,p); M=np.vstack([mat(m0),mat(mp)]);y=M@x%29
 E,piv=rref(np.column_stack([M,y]));free=sorted(set(idx)-set(piv));assert len(free)==2
 N=np.zeros((2,729),int);base=np.zeros(729,int);base[piv]=E[:len(piv),-1]
 for k,j in enumerate(free):N[k,j]=1;N[k,piv]=-E[:len(piv),j]%29
 assert np.all(M@N.T%29==0) and np.all(M@base%29==y)
 print('p',p,'rank',len(piv),'free addresses',[j+1 for j in free],'basis supports',[(np.flatnonzero(v)+1).tolist() for v in N]);print('basis entries',[(int(j+1),int(N[0,j]),int(N[1,j])) for j in np.flatnonzero(N.any(0))]);print('exactly determined',int(sum(~N.any(0))),'target377..383 ambiguities',np.flatnonzero(N.any(0)[376:383]).tolist())
 # rank of added observations on the 2-dimensional kernel, all multiplier pairs
 h=Counter();best=[]
 for q in range(1,27):
  for s in range(1,27):
   m=mapping(q,s);v=np.stack([fold(m,t) for t in N],axis=1);non=np.flatnonzero(v.any(1));rank=0
   if len(non):
    rank=1;u=v[non[0]];rank+=int(np.any((u[0]*v[:,1]-u[1]*v[:,0])%29))
   h[rank]+=1
   if q==s:best.append((q,rank))
 print('third fold rank gains, all 676',dict(h),'same-axis',best)
 for q in (2,3,1033,3301,99,110):
  m=mapping(q,q);v=np.stack([fold(m,t) for t in N],axis=1);obs=(fold(m,x)-fold(m,base))%29;solutions=[(i,j) for i in range(29) for j in range(29) if np.all(v@np.array([i,j])%29==obs)];print('third operator',q,'remaining candidates',len(solutions));
  if len(solutions)==1:
   recovered=(base+np.array(solutions[0])@N)%29;assert np.array_equal(recovered,x)
 # Are the two genuine parity mixed projections (27x26 and 26x27) enough as added side information?
 ar,ac=a//27,a%27
 for name,ms in [('remove row0',a[ar!=0]),('remove col0',a[ac!=0])]:
  # here direct coordinates known, not independent manuscript channels
  print(name,'known coordinates',len(ms),'kernel rank',len(rref(N[:,ms])[1]))
# Actual LP2 projections into 702 positions; test fixed dimension-preserving checksums vs known LP1.
print('all 27 row/column deletions, actual LP2 index and GP sums')
X=x.reshape(27,27)
for ax in (0,1):
 i=X.sum(ax);g=P[X].sum(ax);print('axis',ax,'deleted slice index range',int(i.min()),int(i.max()),'GP range',int(g.min()),int(g.max()),'zero count range',int((X==0).sum(ax).min()),int((X==0).sum(ax).max()))
# Full reflection parity decomposition, demonstrative independent random signal.
rng=np.random.default_rng(53);F=rng.integers(0,29,(53,53));J=np.r_[0,np.arange(52,0,-1)];parts=[];shapes=[]
for s in (1,-1):
 for t in (1,-1):
  Q=(F+s*F[J,:]+t*F[:,J]+s*t*F[J,:][:,J])*pow(4,-1,29)%29
  rr=np.arange(0 if s==1 else 1,27);cc=np.arange(0 if t==1 else 1,27);C=Q[np.ix_(rr,cc)];shapes.append(C.shape)
  r=np.minimum(np.arange(53),J);rsgn=np.where(np.arange(53)>26,s,1);csgn=np.where(np.arange(53)>26,t,1);T=np.zeros((27,27),int);T[np.ix_(rr,cc)]=C;parts.append(T[np.ix_(r,r)]*rsgn[:,None]*csgn[None,:]%29)
assert np.array_equal(sum(parts)%29,F);print('four parity channel sizes',[int(np.prod(q)) for q in shapes],'reconstruction',int(np.sum(sum(parts)%29==F)),'if mixed missing free values',2*702)
