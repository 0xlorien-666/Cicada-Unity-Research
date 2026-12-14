from pathlib import Path
exec(Path(__file__).with_name('lp1_branches_followup.py').read_text().split('T={')[0])
A=np.array([[272,138,341,131,151],[366,199,130,320,18],[226,245,91,245,226],[18,320,130,199,366],[151,131,341,138,272]])
B=np.array([[434,1311,312,278,966],[204,812,934,280,1071],[626,620,809,620,626],[1071,280,934,812,204],[966,278,312,1311,434]])
def L(g):return np.r_[g.sum(1),g.sum(0),np.trace(g),np.trace(np.fliplr(g))]
def digits(n,b):
 out=[]
 while n:out.append(n%b);n//=b
 return out[::-1]
for name,g in [('A',A),('B',B),('A+B',A+B),('B-A',B-A)]:
 print(name,'nontrivial split bases 2..100',[b for b in range(2,101) if len(set(L(g%b)))==1])
 for b in [8,16,27,29]: print('base',b,'q lines',L(g//b),'r lines',L(g%b),'center',divmod(int(g[2,2]),b))
for M,C in [(1033,91),(3301,809)]:
 hits=[]
 for b in range(2,101):
  ds=digits(M,b); rev=sum(v*b**i for i,v in enumerate(ds)); mid=sum(v*b**i for i,v in enumerate(ds[1:-1][::-1]));
  for k,v in [('reverse',rev),('digit sum',sum(ds)),('digit product',math.prod(ds)),('middle digits',mid),('sum squares',sum(x*x for x in ds)),('quotient',M//b),('remainder',M%b)]:
   if v==C:hits.append((b,k))
 print('constant centre direct tests',M,C,hits)
print('sum split base 27 grids', (A+B)//27, (A+B)%27,sep='\n')
# Compare all D4 relative orientations; 180 degree symmetry means only 4 distinct.
for j,g in enumerate([np.rot90(v,k) for v in (B,np.fliplr(B)) for k in range(4)]):
 print('orientation',j,'sum magic q/r base27',len(set(L((A+g)%27)))==1,'line remainders',L((A+g)%27))
# Controls: preserve magic property and central symmetry using simultaneous paired row/column permutations of B.
from itertools import permutations
perms=[p for p in permutations(range(5)) if all(p[4-i]==4-p[i] for i in range(5))]
Gs=[]
for p in perms:
 for q in perms:
  g=B[np.ix_(p,q)]
  if len(set(L(g)))==1 and not any(np.array_equal(g,h) for h in Gs): Gs.append(g)
print('magic-preserving paired permutations',len(Gs),'base27 sum splits',sum(len(set(L((A+g)%27)))==1 for g in Gs))
pages={p['number']:(t,r) for i in range(7,18) for p,t,r in page_arrays(i)}
t,r=pages[6];u,s=pages[7];j=len(seq(u[:list(re.finditer(r'<[^>]*>',u))[-1].start()]));frags=[r[:71],r[71:],s[:j],s[j:]]
for name,v in zip(['p6 pre','p6 tail','p7 black','p7 red'],frags):
 S=int(gp[v].sum());print(name,len(v),S,'phi(sum)',sp.totient(S))
for name,v in [('full',np.concatenate([r,s])),('short',np.concatenate(frags[1:3])),('long',np.concatenate(frags[1:])),('short complement',np.concatenate([frags[0],frags[3]])),('long complement',frags[0])]:
 S=int(gp[v].sum()); print(name,len(v),S,'phi',sp.totient(S),'base29 count',digits(len(v),29))
print('p56 length',len(pages[56][1]), 'p56 sum raw',gp[pages[56][1]].sum())
for k in [55,57]:
 pp=[k-6,k-7];print('reflection',k,pp,[(p,len(pages[p][1]),int(gp[pages[p][1]].sum())) for p in pp], 'totals',sum(len(pages[p][1]) for p in pp),sum(int(gp[pages[p][1]].sum()) for p in pp))
# All 55 adjacent unsolved page pairs and target lengths (fixed 404) and every heading split across those pairs.
print('adjacent full LP2 0..55 length404',[(p,p+1) for p in range(55) if len(pages[p][1])+len(pages[p+1][1])==404])
# Test unique 1440 totient of two portions complementary to nested red boundaries, with fixed page6 counts and p7 red positions.
rng=np.random.default_rng(3301);N=49999;sh=np.array([rng.permutation(gp[r])[:71].sum() for _ in range(N)]);phi=np.array([int(sp.totient(int(x))) for x in np.unique(np.r_[sh,sh+int(gp[s[j:]].sum())])]);keys=np.unique(np.r_[sh,sh+int(gp[s[j:]].sum())]);a0=phi[np.searchsorted(keys,sh)];a1=phi[np.searchsorted(keys,sh+int(gp[s[j:]].sum()) )]; print('shuffle p6 prefix both totients1440',sum((a0==1440)&(a1==1440)),N,'same totient',sum(a0==a1))
# Fixed prefix/suffix split on all eligible adjacent page pairs, no optimized boundaries.
for p in range(55):
 u=pages[p][1]; v=pages[p+1][1]
 if len(u)<71 or len(v)<14:continue
 S=int(gp[u[:71]].sum()); T=int(gp[v[-14:]].sum()); x=int(sp.totient(S)); y=int(sp.totient(S+T));
 if x==y or p in [6,21]:print('fixed71/14 pair',p,p+1,'n',len(u)+len(v),'sum',int(gp[u].sum()+gp[v].sum()),'prefix,suffix',S,T,'totients',x,y)
# A concrete zero-line-sum perturbation changes the centre without changing the constant or rotational symmetry.
vars=sp.symbols('v:13'); h=sp.Matrix(5,5,lambda r,c:vars[min(5*r+c,24-(5*r+c))]); equations=list(h*sp.ones(5,1))+list(sp.ones(1,5)*h)+[sp.trace(h),sum(h[i,4-i] for i in range(5))];
for vv in sp.linear_eq_to_matrix(equations,vars)[0].nullspace():
 if vv[12]!=0:
  lcm=sp.ilcm(*[v.q for v in vv]); hh=np.array(h.subs(dict(zip(vars,vv*lcm)))).astype(int); print('centre-changing zero sum matrix',hh,'new centre A',A[2,2]+hh[2,2],'new min',np.min(A+hh));break
