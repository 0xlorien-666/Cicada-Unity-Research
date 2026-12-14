from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
from functools import lru_cache
rng=np.random.default_rng(20261208)
p,t,r=list(page_arrays(9))[5]; A,B,C=r[17:38],r[38:45],r[45:68]; assert [int(gp[x].sum()) for x in (A,B,C)]==[1033,279,1229]
print('ARCHIVE fragments')
for label,q in [('A',A),('B',B),('C',C),('AB',np.r_[A,B]),('BC',np.r_[B,C]),('AC',np.r_[A,C]),('ABC',np.r_[A,B,C])]:
 s=int(gp[q].sum());print(label,len(q),s,sp.factorint(s),'mod29',s%29,'index sum',q.sum())
print('FOLD 21 to 7',gp[A].reshape(3,7).sum(0));print('FOLD 28 to 7',gp[np.r_[A,B]].reshape(4,7).sum(0));print('FOLD 51 to 17',gp[np.r_[A,B,C]].reshape(3,17).sum(0))
# Test the newly identified 28-rune block, in its natural field. Restrict to exact length, no padding.
n=28; w=2; assert sp.n_order(w,29)==28
M=np.array([[pow(w,i*j,29) for j in range(n)] for i in range(n)]); I=M[:,(-np.arange(n))%n]*pow(n,-1,29)%29; assert np.array_equal(M@I%29,np.eye(n,dtype=int))
V=np.r_[A,B]; idx=V@M%29; prime=gp[V]@M%29; print('AB spectra index',idx.tolist(),'prime',prime.tolist());print('AB nonDC zeros',np.flatnonzero(idx[1:]==0)+1,np.flatnonzero(prime[1:]==0)+1)
# Preserve both component sums under null. Compare full zero-count and lower-order harmonic count.
N=19999; W=np.concatenate([q[rng.random((N,len(q))).argsort(-1)] for q in (A,B)],axis=1); orders=np.array([28//math.gcd(k,28) for k in range(28)]); low=(orders>1)&(orders<=7)
for label,x,obs in [('index',W,idx),('prime',gp[W],prime)]:
 z=x@M%29==0; print('AB null',label,'zero count',sum(obs[1:]==0),'tail',sum(z[:,1:].sum(1)>=sum(obs[1:]==0)),'low order zeros',sum(obs[low]==0),'tail',sum(z[:,low].sum(1)>=sum(obs[low]==0)),'/',N)
# New invertible, root-order-dependent filter on 28 positions. Use projection onto harmonics of order dividing 4,7,14 (no DC), double or negate selected components. No fit to arbitrary bin sets.
filters=[];names=[]
for order in [2,4,7,14,28]:
 for scale in [28,2,15,12,17]:
  k=np.ones(n,int);k[(orders>1)&(order%orders==0)]=scale
  filters.append((M*k)@I%29);names.append((order,scale))
# Deduplicate. DC fixed, all scales nonzero so each is invertible.
K,ids=np.unique(np.array(filters),axis=0,return_index=True);names=[names[i] for i in ids];assert np.all(K.sum(1)%29==1)
# Train on solved sections. Score improvement for this fragment against full same-search null.
c=np.ones((29,29));
for i in solved:
 q=decode(i);np.add.at(c,(q[:-1],q[1:]),1)
log=np.log(c/c.sum(1,keepdims=True))
def score(x):return log[x[...,:-1],x[...,1:]].mean(-1)
sc=score(V@K%29);best=sc.argmax();print('filter n',len(K),'raw',score(V),'best',sc[best],names[best]); null=score(np.einsum("ni,kij->nkj",W,K)%29).max(1);print('filter null',sum(null>=sc[best]),'/',N)
# Transfer the fixed best rule to every naturally bounded 28-rune fragment (line, sentence, line+period) without retuning. Compare change against within-fragment permutations, using a leave-one-section-out language score for solved data.
for label,ids,plain in [('LP1 solved',range(7),True),('LP2 unsolved',range(7,16),False),('LP2 solved',[16,17],True)]:
 records=[]
 for i in ids:
  for p,t,r in page_arrays(i,plain):
   spans=set()
   for pattern in [r'\n+',r'\.+',r'[.\n]+']:
    st=0
    for f in re.split(pattern,t):
     l=len(seq(f));
     if l==28:spans.add((st,st+l))
     st+=l
   for a0,b0 in sorted(spans):records.append((i,p['filename'],r[a0:b0]))
 if not records:print('transfer',label,'none');continue
 delta=[]
 for i,fn,q in records:
  c2=np.ones((29,29))
  for j in solved:
   if j==i:continue
   vv=decode(j);np.add.at(c2,(vv[:-1],vv[1:]),1)
  lg=np.log(c2/c2.sum(1,keepdims=True));o=q@K[best]%29;delta.append(lg[o[:-1],o[1:]].mean()-lg[q[:-1],q[1:]].mean())
 print('transfer',label,'n',len(delta),'improved',sum(x>0 for x in delta),'mean',np.mean(delta),'section counts',collections.Counter(i for i,_,_ in records))
# Exact root-of-unity cancellation over rationals: if a prime-order cyclotomic polynomial divides a polynomial with integer coefficients, sum at x=1 is divisible by that prime.
print('Cyclotomic obstruction A sum mod7',1033%7,'ABC sum mod17',2541%17)
# Integer resultant: identifies characteristics in which the folded polynomial and cyclotomic polynomial share roots.
x=sp.Symbol('x'); results={}
for label,q,n in [('A',A,7),('B',B,7),('AB',np.r_[A,B],7),('ABC',np.r_[A,B,C],17)]:
 v=gp[q].reshape(-1,n).sum(0); poly=sum(int(a)*x**i for i,a in enumerate(v)); R=abs(int(sp.resultant(poly,sp.cyclotomic_poly(n,x),x))); results[label]=R; print(label,'resultant',R,'factors',sp.factorint(R,limit=10000))
print('gcds',[(a,b,math.gcd(results[a],results[b])) for a,b in [('A','B'),('A','AB'),('A','ABC'),('AB','ABC')]])
